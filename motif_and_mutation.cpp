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

// Same search, but also stores the position (counting from 1) of every match.
// Returns how many positions were stored.
int findMotifPositions(const char* sequence, const char* motif, int* positions) {
    if (*motif == '\0') {
        return 0;
    }

    int count = 0;
    const char* start = sequence;

    while (*start != '\0' && count < MAXIMUM_RESULTS) {   // stop if the results array is full
        if (motifMatchesHere(start, motif)) {
            positions[count] = (start - sequence) + 1;    // pointer subtraction + 1 = human position
            count++;
        }
        start++;
    }
    return count;
}

// Purines are A and G. Everything else (C, T) is treated as not a purine.
bool isPurine(char base) {
    return base == 'A' || base == 'G';
}

// Compares reference and sample letter by letter.
// Fills the mutations array and returns how many mutations were stored.
// If the sequences have different lengths, only the shared part is compared.
int compareSequences(const char* reference, const char* sample, Mutation* mutations) {
    int count = 0;
    const char* referencePointer = reference;
    const char* samplePointer = sample;

    // Loop while NEITHER pointer has reached its null character.
    while (*referencePointer != '\0' && *samplePointer != '\0') {
        if (*referencePointer != *samplePointer && count < MAXIMUM_RESULTS) {
            mutations[count].position = (referencePointer - reference) + 1;
            mutations[count].referenceBase = *referencePointer;
            mutations[count].newBase = *samplePointer;
            // Same family (both purines or both pyrimidines) = transition.
            if (isPurine(*referencePointer) == isPurine(*samplePointer)) {
                strcpy(mutations[count].mutationType, "transition");
            } else {
                strcpy(mutations[count].mutationType, "transversion");
            }
            count++;
        }
        referencePointer++;
        samplePointer++;
    }
    return count;
}