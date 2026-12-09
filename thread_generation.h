#ifndef THREAD_GENERATION_H
#define THREAD_GENERATION_H
#include "NGSNGS_cli.h"
#define LENS 10000

// simulates the reads of the options in mypars, after main has set the derived values
// (read_cycle, length_type, ...) at the end of arg_struct
void simulate_reads(arg_struct *mypars);

#endif
