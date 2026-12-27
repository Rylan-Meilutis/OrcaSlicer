#include "BackgroundSlicingProcess.hpp"

#import <Foundation/Foundation.h>
#include <exception>

namespace Slic3r {

void BackgroundSlicingProcess::call_process_mac(std::exception_ptr &ex) noexcept
{
    // A slice remains user-requested work when the window is obscured. Keep
    // App Nap from throttling its workers, without keeping the Mac awake.
    // The synchronous block also ends the activity on cancel and error.
    @autoreleasepool {
        [[NSProcessInfo processInfo] performActivityWithOptions:NSActivityUserInitiatedAllowingIdleSystemSleep
                                                       reason:@"Slicing print job"
                                                   usingBlock:^{ this->call_process(ex); }];
    }
}

} // namespace Slic3r
