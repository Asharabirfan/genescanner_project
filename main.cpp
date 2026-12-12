#include <iostream>
#include <cstring>
#include "genescan.h"

using namespace std;

int main() {
    char referenceSequence[MAXIMUM_SEQUENCE_LENGTH] = "";
    char sampleSequence[MAXIMUM_SEQUENCE_LENGTH] = "";
    bool referenceLoaded = false;                       
    bool sampleLoaded = false;                               

    Mutation mutations[MAXIMUM_RESULTS];
    int mutationCount = 0;

    OpenReadingFrame frames[MAXIMUM_RESULTS];
    int frameCount = 0;

    int positions[MAXIMUM_RESULTS];
    int choice = -1;

    do {
        cout << "\n===== GENESCAN: DNA SEQUENCE ANALYZER =====\n";
        cout << "1. Load reference sequence from file\n";
        cout << "2. Load sample sequence from file\n";
        cout << "3. Show guanine-cytosine content and richest window\n";
        cout << "4. Search for a motif\n";
        cout << "5. Compare reference with sample (mutations)\n";
        cout << "6. Find open reading frames\n";
        cout << "7. Show reverse complement\n";
        cout << "8. Save report to file\n";
        cout << "0. Exit\n";
        cout << "Enter your choice: ";

        if (!(cin >> choice)) {
            cout << "Invalid input. Please enter a number.\n";
            cin.clear();
            cin.ignore(1000, '\n');
            choice = -1;  // // wrong input like don't treat it as Exit, show the menu again
            continue;
        }

        switch (choice) {
            case 1: {
                char fileName[256];
                cout << "Enter reference file name: ";
                cin >> fileName;
                if (loadSequenceFromFile(fileName, referenceSequence)) {
                    referenceLoaded = true;
                    // Reset previous results when new reference is loaded
                    mutationCount = 0;
                    frameCount = 0;
                    cout << "Reference sequence loaded successfully (" << strlen(referenceSequence) << " bases).\n";
                } else {
        
                    referenceLoaded = false;   
                    mutationCount = 0;
                    frameCount = 0;
                }
                
        
                break;
            }
            case 2: {
                char fileName[256];
                cout << "Enter sample file name: ";
                cin >> fileName;
                if (loadSequenceFromFile(fileName, sampleSequence)) {
                    sampleLoaded = true;
                    mutationCount = 0;
                    cout << "Sample sequence loaded successfully (" << strlen(sampleSequence) << " bases).\n";
              
                 } else {
                    sampleLoaded = false;
                    mutationCount = 0;
                }
                break;
            }
            case 3: {
                if (!referenceLoaded) {
                    cout << "Please load a reference sequence first (Option 1).\n";
                    break;
                }
                double gcPercent = calculateGCPercentage(referenceSequence);
                cout << "Overall GC Content: " << gcPercent << "%\n";

                int windowSize;
                cout << "Enter window size to find richest GC region: ";
                if (!(cin >> windowSize)) {
                    cout << "Invalid window size.\n";
                    cin.clear();
                    cin.ignore(1000, '\n');
                    break;
                }

                int bestPos = 0;
                double bestPercent = 0.0;
                findRichestWindow(referenceSequence, windowSize, &bestPos, &bestPercent);

                if (bestPos == 0) {
                    cout << "Window size is invalid or larger than the sequence length.\n";
                } else {
                    cout << "Richest window starts at position " << bestPos
                         << " with " << bestPercent << "% GC content.\n";
                }
                break;
            }
            case 4: {
                if (!referenceLoaded) {
                    cout << "Please load a reference sequence first (Option 1).\n";
                    break;
                }
                char motif[MAXIMUM_SEQUENCE_LENGTH];
                cout << "Enter motif to search for: ";
                cin >> motif;
                convertToUppercase(motif);

                if (!isValidDNA(motif)) {
                    cout << "Invalid motif. Use only A, C, G, and T.\n";
                    break;
                }

                int totalMatches = countMotif(referenceSequence, motif);
                int storedCount = findMotifPositions(referenceSequence, motif, positions);

                cout << "Total matches found: " << totalMatches << "\n";
                if (storedCount > 0) {
                    cout << "Positions (starting at 1): ";
                    for (int i = 0; i < storedCount; i++) {
                        cout << positions[i] << (i < storedCount - 1 ? ", " : "\n");
                    }
                }
                break;
            }
            case 5: {
                if (!referenceLoaded || !sampleLoaded) {
                    cout << "Please load both reference (Option 1) and sample (Option 2) sequences first.\n";
                    break;
                }
                if (strlen(referenceSequence) != strlen(sampleSequence)) {
                    cout << "Warning: Sequences have different lengths. Comparing only the overlapping portion.\n";
                }

                mutationCount = compareSequences(referenceSequence, sampleSequence, mutations);
                cout << "Mutations found: " << mutationCount << "\n";
                for (int i = 0; i < mutationCount; i++) {
                    cout << "  Position " << mutations[i].position
                         << " : " << mutations[i].referenceBase
                         << " -> " << mutations[i].newBase
                         << " (" << mutations[i].mutationType << ")\n";
                }
                break;
            }
            case 6: {
                if (!referenceLoaded) {
                    cout << "Please load a reference sequence first (Option 1).\n";
                    break;
                }
                frameCount = findOpenReadingFrames(referenceSequence, frames);
                cout << "Open Reading Frames found: " << frameCount << "\n";
                for (int i = 0; i < frameCount; i++) {
                    cout << "  Frame " << (i + 1)
                         << ": Start = " << frames[i].startPosition
                         << ", End = " << frames[i].endPosition
                         << ", Length = " << frames[i].lengthInBases << " bases\n";
                }
                break;
            }
            case 7: {
                if (!referenceLoaded) {
                    cout << "Please load a reference sequence first (Option 1).\n";
                    break;
                }
                char revComp[MAXIMUM_SEQUENCE_LENGTH];
                reverseComplement(referenceSequence, revComp);
                cout << "Original : " << referenceSequence << "\n";
                cout << "Rev Comp : " << revComp << "\n";
                break;
            }
            case 8: {
                if (!referenceLoaded) {
                    cout << "Please load a reference sequence first (Option 1).\n";
                    break;
                }
                char outFileName[256];
                cout << "Enter output report file name (e.g., report.txt): ";
                cin >> outFileName;

                double gcPercent = calculateGCPercentage(referenceSequence);
                // Ensure frames are calculated if user hasn't run Option 6 yet
                if (frameCount == 0) {
                    frameCount = findOpenReadingFrames(referenceSequence, frames);
                }
                if (sampleLoaded && mutationCount == 0) {
                    mutationCount = compareSequences(referenceSequence, sampleSequence, mutations);
                }

                if (saveReportToFile(outFileName, referenceSequence, gcPercent,
                                     mutations, mutationCount, frames, frameCount)) {
                    cout << "Report saved successfully to " << outFileName << ".\n";
                } else {
                    cout << "Error: Could not write to file.\n";
                }
                break;
            }
            case 0:
                cout << "Exiting GeneScan. Goodbye!\n";
                break;
            default:
                cout << "Invalid choice. Please select an option between 0 and 8.\n";
        }
    } while (choice != 0);

    return 0;
}
