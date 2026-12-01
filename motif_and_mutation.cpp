// motif_and_mutation.cpp
// Owner: Member 2
// Contains: motif counting, motif positions, purine check, mutation comparison.

#include <cstring>      // strcpy
#include "genescan.h"

// Helper: does the motif match starting exactly at 'start'?
// Private to this file (static). Defined above the functions that use it.
static bool motifMatchesHere(const char* start, const char* motif) {
    int offset = 0;
    while (*(motif + offset) != '\0') {            // go through every letter of the motif
        if (*(start + offset) != *(motif + offset)) {
            return false;                          // a letter differs, or the sequence ended early
        }
        offset++;
    }
    return true;                                   // every letter of the motif matched
}