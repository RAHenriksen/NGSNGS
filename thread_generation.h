#ifndef THREAD_GENERATION_H
#define THREAD_GENERATION_H
#include "NGSNGS_cli.h"
#define LENS 10000

// simulates the reads of the options in mypars, after main has set the derived values
// (ReadCycle, LengthType, ...) at the end of argStruct
void simulate_reads(argStruct *mypars);

#endif
