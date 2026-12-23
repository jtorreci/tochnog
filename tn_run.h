#ifndef TN_RUN_H
#define TN_RUN_H

// Embedded entry point (P3.8, wave 6, odd/factory/w6-team-a.md).
// The contract is fixed by the orchestrator: team A implements it in
// tn_run.cc, team B's second-run matrix (tests/unit) calls it.

namespace tn {

// Runs one Tochnog calculation exactly as the command line does with the
// same arguments in the current working directory, inside a fresh
// RunContext that is destroyed (worker pool joined) before it returns.
// Returns the exit status the command line would have returned; it never
// calls exit(), _exit() or abort(). stdout, stderr and every output file
// are byte-identical to the command line run. One call at a time per
// process; calls may follow each other in the same process.
int run_main( int argc, char* argv[] );

} // namespace tn

#endif
