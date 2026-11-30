#ifndef GENESCAN_H
#define GENESCAN_H

const int MAXIMUM_SEQUENCE_LENGTH = 1000;
const int MAXIMUM_RESULTS = 100;
struct Mutation {
    int position;  // position where the letters differ (counting from 1)
    char referenceBase;  // letter in the reference sequence
    char newBase;  // letter in the sample sequence
    char mutationType[15];  // the text transition or transversion
};

struct OpenReadingFrame {
    int startPosition;  // position of the first letter of ATG (counting from 1)
    int endPosition;  // position of the last letter of the stop codon
    int lengthInBases;  // number of letters from start to end, inclusive
};

// Member 1
void convertToUppercase(char* sequence);
bool isValidDNA(const char* sequence);
bool loadSequenceFromFile(const char* fileName, char* sequence);
double calculateGCPercentage(const char* sequence);
void findRichestWindow(const char* sequence, int windowSize,
                       int* bestStartPosition, double* bestPercentage);
bool saveReportToFile(const char* fileName, const char* sequence,
                      double gcPercentage,
                      const Mutation* mutations, int mutationCount,
                      const OpenReadingFrame* frames, int frameCount);

// Member 2
int countMotif(const char* sequence, const char* motif);
int findMotifPositions(const char* sequence, const char* motif, int* positions);
bool isPurine(char base);
int compareSequences(const char* reference, const char* sample, Mutation* mutations);

// Member 3
char complementOf(char base);
void reverseComplement(const char* sequence, char* result);
int findOpenReadingFrames(const char* sequence, OpenReadingFrame* frames);

#endif