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

// Counts how many times the motif appears, including overlapping matches.
// Example: sequence ATATA, motif ATA -> 2 (positions 1 and 3).
int countMotif(const char* sequence, const char* motif) {
    if (*motif == '\0') {                          // empty motif: nothing to search for
        return 0;
    }

    int count = 0;
    const char* start = sequence;                  // start points at the first letter

    while (*start != '\0') {
        if (motifMatchesHere(start, motif)) {
            count++;
        }
        start++;                                   // always move forward ONE letter (keeps overlaps)
    }
    return count;
}