"""Exercise the publisher's actual shell gate without network or artifacts."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/publish_release.yml"


class ReleaseDestinationTest(unittest.TestCase):
    def test_only_publishing_or_explicit_dispatch_builds_packages(self):
        build = WORKFLOW.with_name("build_all.yml").read_text()
        events = build.split("\non:\n", 1)[1].split("\nconcurrency:", 1)[0]
        self.assertEqual(re.findall(r"^  (\w+):", events, re.MULTILINE), ["release", "workflow_dispatch"])
        self.assertIn("  release:\n    types: [published]", events)
        self.assertIn("name: release-target", build)

    def test_fork_does_not_inherit_schedules(self):
        # Mainline occasionally adds new maintenance jobs; do not restart timers in the fork.
        for workflow in WORKFLOW.parent.glob("*.y*ml"):
            with self.subTest(workflow=workflow.name):
                self.assertNotRegex(workflow.read_text(), r"(?m)^\s+schedule\s*:")

    def test_winget_is_restricted_to_upstream(self):
        source = WORKFLOW.with_name("winget_updater.yml").read_text()
        job = source.split("  publish:\n", 1)[1]
        self.assertIn("\n    if: github.repository == 'OrcaSlicer/OrcaSlicer'\n", job)
        self.assertLess(job.index("    if:"), job.index("    steps:"))


@unittest.skipUnless(shutil.which("bash") and shutil.which("jq"), "bash and jq required")
class ReleaseBuildGateTest(unittest.TestCase):
    @staticmethod
    def workflow_step(name):
        source = WORKFLOW.read_text()
        step = source.split(f"      - name: {name}\n", 1)[1]
        step = step.split("\n      - name:", 1)[0]
        script = step.split("        run: |\n", 1)[1]
        return step, "\n".join(line[10:] for line in script.splitlines())

    def test_publisher_authorization_uses_original_requestor(self):
        step, script = self.workflow_step("Restrict to the release publishers")
        self.assertIn("github.event.workflow_run.actor.login", step)
        for publishers, requestor, accepted in (
            ("alice,bob", "bob", True),
            ("alice, bob", "alice", True),
            ("alice", "ali", False),
            ("alice", "mallory", False),
            ("", "alice", False),
        ):
            with self.subTest(publishers=publishers, requestor=requestor):
                result = subprocess.run(
                    ["bash", "-c", script],
                    env=dict(os.environ, PUBLISHERS=publishers, REQUESTOR=requestor),
                    capture_output=True, text=True, timeout=5)
                self.assertEqual(result.returncode == 0, accepted, result.stdout + result.stderr)

    def check_gate(self, *, accepted=False, annotated=False, tag_sha="abc",
                   wait=False, pending=False, **overrides):
        _, script = self.workflow_step("Verify source build run")
        info = dict(workflowName="Build all", event="release", status="completed",
                    conclusion="success", headSha="abc")
        info.update(overrides)
        env = dict(os.environ, RUN_ID="123", GITHUB_REPOSITORY="owner/repo",
                   TAG="v2.6.0-rme.10", WAIT_FOR_BUILD=str(wait).lower(),
                   MOCK_INFO=json.dumps(info), MOCK_SHA=tag_sha,
                   MOCK_REF=json.dumps({"object": {
                       "type": "tag" if annotated else "commit",
                       "sha": "annotated-object" if annotated else tag_sha}}))
        # Shell functions mock gh and sleep while exercising real bash/jq parsing.
        mocks = r'''
          gh() {
            if [ "$1 $2" = 'run view' ]; then
              if [ "$pending" = true ] && [ ! -f "$marker" ]; then
                printf '%s' "$MOCK_INFO" | jq '.status = "in_progress"'
              else
                printf '%s' "$MOCK_INFO"
              fi
            elif [[ "$2" == */git/ref/tags/* ]]; then
              printf '%s' "$MOCK_REF"
            elif [[ "$2" == */git/tags/* ]]; then
              printf '%s' "$MOCK_SHA"
            else
              echo 'Unexpected gh request' >&2; return 1
            fi
          }
          sleep() { touch "$marker"; }
        '''
        with tempfile.TemporaryDirectory() as tmp:
            env.update(marker=str(Path(tmp) / "waited"), pending=str(pending).lower())
            result = subprocess.run(["bash", "-c", mocks + script], env=env,
                                    capture_output=True, text=True, timeout=5)
        self.assertEqual(result.returncode == 0, accepted, result.stdout + result.stderr)

    def test_successful_matching_release(self):
        self.check_gate(accepted=True)

    def test_push(self):
        self.check_gate(event="push")

    def test_successful_manual_annotated_tag(self):
        self.check_gate(accepted=True, event="workflow_dispatch", annotated=True)

    def test_wrong_workflow(self):
        self.check_gate(workflowName="Check profiles")

    def test_pull_request(self):
        self.check_gate(event="pull_request")

    def test_wrong_commit(self):
        self.check_gate(tag_sha="old-commit")

    def test_failed_or_cancelled_build(self):
        for conclusion in ("failure", "cancelled", "skipped", ""):
            with self.subTest(conclusion=conclusion):
                self.check_gate(conclusion=conclusion)

    def test_attach_only_rejects_unfinished_build(self):
        self.check_gate(status="in_progress")

    def test_stable_waits_for_success(self):
        self.check_gate(accepted=True, wait=True, pending=True)

    def test_stable_waits_but_rejects_failure(self):
        self.check_gate(wait=True, pending=True, conclusion="failure")

    def test_published_release_identity(self):
        step, script = self.workflow_step("Identify the published release that started this build")
        self.assertIn("github.event.workflow_run.event == 'release'", step)
        mocks = r'''
          gh() {
            case "$*" in
              'run download 123 --repo owner/repo --name release-target --dir target')
                mkdir target
                printf '%s' "$MOCK_TARGET" > target/release.json ;;
              'api repos/owner/repo/releases/42') printf '%s' "$MOCK_RELEASE" ;;
              *) echo 'Unexpected gh request' >&2; return 1 ;;
            esac
          }
        '''
        tag = "v2.6.0-rme.11"
        target = dict(id=42, tag=tag)
        published = dict(id=42, tag_name=tag, draft=False)
        for name, artifact, release, accepted in (
            ("matching release", target, published, True),
            ("missing ID", dict(tag=tag), published, False),
            ("wrong ID", dict(target, id=43), published, False),
            ("non-numeric ID", dict(target, id="42"), published, False),
            ("missing tag", dict(id=42), published, False),
            ("invalid tag", dict(target, tag="bad tag"), dict(published, tag_name="bad tag"), False),
            ("renamed tag", target, dict(published, tag_name="v2.6.0-rme.12"), False),
            ("draft", target, dict(published, draft=True), False),
        ):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                output = Path(tmp) / "env"
                env = dict(os.environ, RUN_ID="123", GITHUB_REPOSITORY="owner/repo",
                           GITHUB_ENV=str(output), MOCK_TARGET=json.dumps(artifact),
                           MOCK_RELEASE=json.dumps(release))
                result = subprocess.run(["bash", "-c", mocks + script], env=env, cwd=tmp,
                                        capture_output=True, text=True, timeout=5)
                self.assertEqual(result.returncode == 0, accepted, result.stdout + result.stderr)
                if accepted:
                    self.assertEqual(output.read_text(), f"TAG={tag}\n")
                else:
                    self.assertFalse(output.exists())

    def test_untagged_draft_does_not_block_matching_release(self):
        step, script = self.workflow_step("Resolve matching draft for a manual build")
        self.assertIn("github.event.workflow_run.event == 'workflow_dispatch'", step)
        mocks = r'''
          gh() {
            case "$*" in
              *--paginate*) printf 'old-draft\nv2\n' ;;
              *matching-refs/tags/old-draft*) printf '[]' ;;
              *matching-refs/tags/v2*) printf '%s' '[
                {"ref":"refs/tags/v2","object":{"type":"commit","sha":"abc"}},
                {"ref":"refs/tags/v20","object":{"type":"commit","sha":"abc"}}
              ]' ;;
              *) echo 'Unexpected gh request' >&2; return 1 ;;
            esac
          }
        '''
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "env"
            env = dict(os.environ, GITHUB_REPOSITORY="owner/repo", HEAD_SHA="abc",
                       GITHUB_ENV=str(output))
            result = subprocess.run(["bash", "-c", mocks + script], env=env,
                                    capture_output=True, text=True, timeout=5)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(output.read_text(), "TAG=v2\n")


if __name__ == "__main__":
    unittest.main()
