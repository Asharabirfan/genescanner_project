#include "genescan.h"

char complementOf(char base) {
    if (base == 'A') return 'T';
    else if (base == 'T') return 'A';
    else if (base == 'C') return 'G';
    else if (base == 'G') return 'C';
    else return '?';
}

void reverseComplement(const char* sequence, char* result) {
    int length = 0;
    const char* temp = sequence;
    while (*temp != '\0') {
        length++;
        temp++;    
    }
    if (length == 0) {
        *result = '\0';
        return;
    }

    const char* reader = sequence + length - 1;  
    char* writer = result;

    for (int count = 0; count < length; count++) {
        *writer = complementOf(*reader);
        writer++;
        reader--;
    }

    *writer = '\0';
}

static bool isStopCodon(const char* position) {
    if (position[0] == '\0' || position[1] == '\0' || position[2] == '\0') {
        return false;
    }
    if (position[0] == 'T' && position[1] == 'A' && position[2] == 'A') return true;
    if (position[0] == 'T' && position[1] == 'A' && position[2] == 'G') return true;
    if (position[0] == 'T' && position[1] == 'G' && position[2] == 'A') return true;
    return false;
}

int findOpenReadingFrames(const char* sequence, OpenReadingFrame* frames) {    
    int frameCount = 0;
    const char* start = sequence;

    while (*start != '\0' && *(start + 1) != '\0' && *(start + 2) != '\0') {
        if (*start == 'A' && *(start + 1) == 'T' && *(start + 2) == 'G') {
            const char* codon = start + 3;
            bool foundStop = false;

            while (*codon != '\0' && *(codon + 1) != '\0' && *(codon + 2) != '\0') {     
                if (isStopCodon(codon)) {
                    if (frameCount < MAXIMUM_RESULTS) {
                        frames[frameCount].startPosition = (start - sequence) + 1;
                        frames[frameCount].endPosition = (codon - sequence) + 3;
                        frames[frameCount].lengthInBases = frames[frameCount].endPosition - frames[frameCount].startPosition + 1;
                        frameCount++;
                    }
                    start = codon + 3; // Continue searching right after this frame
                    foundStop = true;
                    break;
                }
                codon += 3;
            }

            if (foundStop) {
                continue;
            }
        }
        start++;
    }

    return frameCount;
}
