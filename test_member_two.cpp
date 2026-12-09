// test_member_two.cpp
// Temporary test file for Member 2 only. It has its own main().
// Compile: g++ test_member_two.cpp motif_and_mutation.cpp -o test_member_two

#include <iostream>
#include <cstring>
#include "genescan.h"
using namespace std;

int passed = 0, failed = 0;

void check(const char* name, bool ok) {
    cout << (ok ? "PASS  " : "FAIL  ") << name << endl;
    if (ok) passed++; else failed++;
}

int main() {
    int positions[MAXIMUM_RESULTS];
    Mutation mutations[MAXIMUM_RESULTS];

    // countMotif
    check("countMotif ATATA / ATA = 2", countMotif("ATATA", "ATA") == 2);
    check("countMotif AAAA / AA = 3",   countMotif("AAAA", "AA") == 3);
    check("countMotif ATGC / GGG = 0",  countMotif("ATGC", "GGG") == 0);
    check("countMotif empty motif = 0", countMotif("ATGC", "") == 0);
    check("countMotif motif longer than sequence = 0", countMotif("AT", "ATGC") == 0);

    // findMotifPositions
    int n = findMotifPositions("ATATA", "ATA", positions);
    check("findMotifPositions ATATA / ATA -> 2 matches at 1 and 3",
          n == 2 && positions[0] == 1 && positions[1] == 3);

    // isPurine
    check("isPurine A,G true; C,T false",
          isPurine('A') && isPurine('G') && !isPurine('C') && !isPurine('T'));

    // compareSequences
    n = compareSequences("ATGGCG", "ATGACG", mutations);
    check("compare ATGGCG/ATGACG: pos 4, G->A, transition",
          n == 1 && mutations[0].position == 4 && mutations[0].referenceBase == 'G'
          && mutations[0].newBase == 'A' && strcmp(mutations[0].mutationType, "transition") == 0);

    n = compareSequences("ATG", "CTG", mutations);
    check("compare ATG/CTG: pos 1, A->C, transversion",
          n == 1 && mutations[0].position == 1 && mutations[0].referenceBase == 'A'
          && mutations[0].newBase == 'C' && strcmp(mutations[0].mutationType, "transversion") == 0);

    n = compareSequences("ATGC", "ATGC", mutations);
    check("compare identical sequences = 0 mutations", n == 0);

    n = compareSequences("ATGCAA", "ATG", mutations);
    check("compare different lengths: compares shared part only", n == 0);

    cout << "\n" << passed << " passed, " << failed << " failed" << endl;
    return failed;
}