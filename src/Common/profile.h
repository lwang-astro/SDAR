#pragma once

#include <sys/time.h>
#include <cassert>

namespace COMM {
    //! Profile class to measure the performance
    struct TimeMeasure{
        double time;
        bool measuring; ///< guard flag: true between a paired start() and end()

        TimeMeasure(): time(0.0), measuring(false) {}

        // time measure function
        static double get_wtime() {
            struct timespec ts;
            clock_gettime(CLOCK_MONOTONIC, &ts);
            return ts.tv_sec + 1.e-9 * ts.tv_nsec;
        }

        // time measure start
        void start() {
            // an unpaired start() accumulates the whole monotonic-clock
            // reading into time (offset of order the machine uptime)
            assert(!measuring && "TimeMeasure::start() without paired end()");
            measuring = true;
            time -= get_wtime();
        }

        // time measure end
        void end() {
            assert(measuring && "TimeMeasure::end() without paired start()");
            measuring = false;
            time += get_wtime();
        }
    };
}
