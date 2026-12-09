#include <fstream>
#include <iomanip>
#include <cstring>
#include "genescan.h"
using namespace std;

double calculateGCPercentage(const char* sequence) {
    int GCcount = 0, totalcount = 0;

    const char* current = sequence;
    while (*current != '\0') {
        if (*current == 'G' || *current == 'C') {
            GCcount++;
        }
        totalcount++;
        current++;
    }
    if (totalcount == 0) {
        return 0.0;
    }
    
    return 100 * GCcount / totalcount;
}


void findRichestWindow(const char* sequence, int windowSize, int* bestStartPosition, double* bestPercentage) {
    *bestStartPosition = 0;
    *bestPercentage = 0.0;

    int length = 0;
    const char* current = sequence;
    while (*current != '\0') {
        length++;
        current++;
    }

    if (windowSize <= 0 || windowSize > length) {
        return;
    }

    int numberofWindows = length - windowSize + 1;
    const char* windowStart = sequence;
    for (int windowNumber = 0; windowNumber < numberofWindows; windowNumber++) {
        int GCcount = 0;
        const char* inside = windowStart;
        for (int step = 0; step < windowSize; step++) {
            if (*inside =='G' || *inside == 'C') {
                GCcount++;
            }
            inside++;
        }
        double percentage = 100.0 * GCcount / windowSize;
            if (windowNumber == 0 || percentage > *bestPercentage) {
                *bestPercentage = percentage;
                *bestStartPosition = (windowStart - sequence) + 1;
        }
        windowStart++;
    }
}


bool saveReportToFile(const char* fileName, const char* sequence, double guanineCytosinePercentage, const Mutation* mutations, int mutationCount, const OpenReadingFrame* frames, int frameCount) {
    
    ofstream reportFile(fileName);
    if (!reportFile.is_open()) {
        return false;
    }

    reportFile << fixed << setprecision(1);

    reportFile << "===== GENESCAN REPORT =====" << endl;
    reportFile << "Sequence: " << sequence << endl;
    reportFile << "Length: " << strlen(sequence) << " letters" << endl;
    reportFile << "Guanine-cytosine content: " << guanineCytosinePercentage << " percent" << endl;
    reportFile << endl;

    reportFile << "Mutations found: " << mutationCount << endl;
    for (int index = 0; index < mutationCount; index++) {
        reportFile << "  Position " << mutations[index].position << ": "
                   << mutations[index].referenceBase << " -> "
                   << mutations[index].newBase << " ("
                   << mutations[index].mutationType << ")" << endl;
    }
    reportFile << endl;

    reportFile << "Open reading frames found: " << frameCount << endl;
    for (int index = 0; index < frameCount; index++) {
        reportFile << "  Frame " << index + 1 << ": start " << frames[index].startPosition
                   << ", end " << frames[index].endPosition
                   << ", length " << frames[index].lengthInBases << endl;
    }

    reportFile.close();
    return true;
}