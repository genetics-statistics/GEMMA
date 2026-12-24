/*
    Genome-wide Efficient Mixed Model Association (GEMMA)
    Copyright © 2011-2017, Xiang Zhou
    Copyright © 2017, Peter Carbonetto
    Copyright © 2017-2026, Pjotr Prins

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

// Timing of the steps reported in the log (v10a). GEMMA's "time on ..." lines have always
// been processor time (clock(), summed over all threads of the process); they stay as
// they are, because log parsers read them. Each timed step now also measures elapsed
// (wall-clock) time, printed on the line after it ("wall-clock time, ...").
//
// The timing code keeps its 0.98.5 form:
//   gemma_clock_t time_start = gemma_clock();
//   ...
//   time_opt += (gemma_clock() - time_start) / (double(CLOCKS_PER_SEC) * 60.0);
// The difference of two gemma_clock_t carries both clocks in clock ticks, and dividing it
// gives Minutes {cpu, wall}. Printing a Minutes prints its processor time, exactly as the
// double it replaces did.

#ifndef __TIMING_H__
#define __TIMING_H__

#include <chrono>
#include <ctime>
#include <ostream>

struct gemma_clock_t {
  clock_t cpu;
  std::chrono::steady_clock::time_point wall;
};

inline gemma_clock_t gemma_clock() {
  gemma_clock_t t;
  t.cpu = clock();
  t.wall = std::chrono::steady_clock::now();
  return t;
}

// Both clocks in clock ticks (wall seconds x CLOCKS_PER_SEC).
struct TimeSpan {
  double cpu;
  double wall;
};

inline TimeSpan operator-(const gemma_clock_t &a, const gemma_clock_t &b) {
  TimeSpan s;
  s.cpu = (double)(a.cpu - b.cpu);
  s.wall = std::chrono::duration<double>(a.wall - b.wall).count() * CLOCKS_PER_SEC;
  return s;
}

// Processor and elapsed minutes of a step.
struct Minutes {
  double cpu;
  double wall;
  Minutes() : cpu(0.0), wall(0.0) {}
  Minutes(double v) : cpu(v), wall(v) {} // 0.0 initialisers
  Minutes &operator+=(const Minutes &m) {
    cpu += m.cpu;
    wall += m.wall;
    return *this;
  }
};

inline Minutes operator/(const TimeSpan &s, double d) {
  Minutes m;
  m.cpu = s.cpu / d;
  m.wall = s.wall / d;
  return m;
}

inline std::ostream &operator<<(std::ostream &os, const Minutes &m) {
  return os << m.cpu;
}

#endif
