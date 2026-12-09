#include <iostream>
#include <cctype>
#include <cstring>
#include <fstream>
#include "genescan.h"
using namespace std;

void convertToUppercase(char* sequence) {
    char* current = sequence;
    while (*current != '\0'){
        *current = toupper(*current);
        current++;
    }
}

bool isValidDNA(const char* sequence) {
    if (*sequence == '\0') {
        return false;
    }
    
    const char* current = sequence;
    while (*current != '\0'){
        if (*current != 'A' && *current != 'C' && *current != 'G' && *current != 'T') {
            return false;
        }
        current++;
    }
    return true;
}

static void removeTrailingWhitespace(char* text) {
    int length = strlen(text);
    while (length > 0 && isspace(*(text + length - 1))) {
        length--;
        *(text + length) = '\0';
    }
} 

bool loadSequenceFromFile(const char* fileName, char* sequence) {
    ifstream inputFile(fileName);
    if (!inputFile.is_open()) {
        sequence[0] = '\0';
        return false;
    }

    sequence[0] = '\0';
    inputFile.getline(sequence, MAXIMUM_SEQUENCE_LENGTH);

    if (inputFile.fail() && !inputFile.eof()) {
        cout << "Error: Failed to open \"" << fileName << "\"."<< endl;
    }

    inputFile.close();

    removeTrailingWhitespace(sequence);
    convertToUppercase(sequence);
    return isValidDNA(sequence);
}