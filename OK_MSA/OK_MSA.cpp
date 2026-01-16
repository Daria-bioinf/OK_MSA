//projekt OK_MSA - Daria Piskovtseva i Yuliya Shershen

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <fstream>
#include <cstdlib>
#include <ctime>

using namespace std;

using Alignment = vector<vector<int>>;

struct TabuMove {
    int row;
    int col;
    int ttl;
};

struct Neighbor {
    Alignment alignment;
    int row;
    int col;
    int score;
};


char randomDNAChar() {
    static const char dna[] = { 'A', 'C', 'G', 'T' };
    return dna[rand() % 4];
}

vector<string> generateRandomSequences(int count, int minLen, int maxLen) {
    vector<string> sequences;
    for (int i = 0; i < count; ++i) {
        int len = minLen + rand() % (maxLen - minLen + 1);
        string s;
        for (int j = 0; j < len; ++j)
            s += randomDNAChar();
        sequences.push_back(s);
    }
    return sequences;
}

void saveSequencesToFile(const string& filename,
    const vector<string>& sequences) {
    ofstream fout(filename);
    if (!fout) {
        cerr << "Cannot write to file: " << filename << endl;
        exit(1);
    }
    fout << sequences.size() << endl;
    for (const auto& s : sequences)
        fout << s << endl;
    fout.close();
}


vector<string> readSequencesFromFile(const string& filename) {
    ifstream fin(filename);
    if (!fin) {
        cerr << "Cannot open file: " << filename << endl;
        exit(1);
    }

    int n;
    fin >> n;

    vector<string> sequences(n);
    for (int i = 0; i < n; ++i)
        fin >> sequences[i];

    fin.close();
    return sequences;
}


Alignment buildInitialAlignment(const vector<string>& sequences) {
    int rows = sequences.size();
    int maxLen = 0;

    for (const auto& s : sequences)
        maxLen = max(maxLen, (int)s.size());

    Alignment alignment(rows, vector<int>(maxLen, 0));

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < sequences[i].size(); ++j)
            alignment[i][j] = 1;

    return alignment;
}


void printAlignment(const Alignment& alignment,
    const vector<string>& sequences) {
    int rows = alignment.size();
    int cols = alignment[0].size();

    for (int i = 0; i < rows; ++i) {
        int idx = 0;
        for (int j = 0; j < cols; ++j) {
            if (alignment[i][j] == 1)
                cout << sequences[i][idx++];
            else
                cout << '-';
        }
        cout << endl;
    }
}


int scoreColumn(const Alignment& alignment,
    const vector<string>& sequences,
    int col) {
    int rows = alignment.size();
    int score = 0;

    for (int i = 0; i < rows; ++i) {
        for (int j = i + 1; j < rows; ++j) {

            bool gapI = (alignment[i][col] == 0);
            bool gapJ = (alignment[j][col] == 0);

            if (!gapI && !gapJ) {
                int idxI = 0, idxJ = 0;
                for (int k = 0; k <= col; ++k) {
                    if (alignment[i][k] == 1) idxI++;
                    if (alignment[j][k] == 1) idxJ++;
                }
                char cI = sequences[i][idxI - 1];
                char cJ = sequences[j][idxJ - 1];
                score += (cI == cJ ? 1 : -1);
            }
            else if (gapI != gapJ) {
                int row = gapI ? i : j;
                bool gapOpen = (col == 0 || alignment[row][col - 1] == 1);
                score -= gapOpen ? 2 : 1;
            }
        }
    }
    return score;
}

int scoreAlignment(const Alignment& alignment,
    const vector<string>& sequences) {
    int total = 0;
    for (int c = 0; c < alignment[0].size(); ++c)
        total += scoreColumn(alignment, sequences, c);
    return total;
}


bool isTabu(const vector<TabuMove>& tabuList, int row, int col) {
    for (const auto& t : tabuList)
        if (t.row == row && t.col == col)
            return true;
    return false;
}

void decreaseTabu(vector<TabuMove>& tabuList) {
    for (auto& t : tabuList) t.ttl--;
    tabuList.erase(
        remove_if(tabuList.begin(), tabuList.end(),
            [](const TabuMove& t) { return t.ttl <= 0; }),
        tabuList.end()
    );
}

vector<Neighbor> generateNeighborsTabu(
    const Alignment& current,
    const vector<string>& sequences,
    const vector<TabuMove>& tabuList) {

    vector<Neighbor> neighbors;

    for (int i = 0; i < current.size(); ++i) {
        for (int j = 0; j < current[0].size() - 1; ++j) {

            if (current[i][j] == 1 && current[i][j + 1] == 0) {

                if (isTabu(tabuList, i, j)) continue;

                Alignment next = current;
                swap(next[i][j], next[i][j + 1]);

                int sc = scoreAlignment(next, sequences);
                neighbors.push_back({ next, i, j, sc });
            }
        }
    }
    return neighbors;
}


int main() {

    srand(time(nullptr));

    cout << "Choose mode:\n";
    cout << "1 - Generate random MSA instance\n";
    cout << "2 - Solve MSA from file\n";
    cout << "Your choice: ";

    int choice;
    cin >> choice;

    if (choice == 1) {
        int count, minLen, maxLen;
        string outFile;

        cout << "Number of sequences: ";
        cin >> count;
        cout << "Min length: ";
        cin >> minLen;
        cout << "Max length: ";
        cin >> maxLen;
        cout << "Output filename: ";
        cin >> outFile;

        auto sequences = generateRandomSequences(count, minLen, maxLen);
        saveSequencesToFile(outFile, sequences);

        cout << "Instance saved to file: " << outFile << endl;
        return 0;
    }


    string filename;
    cout << "Enter input filename: ";
    cin >> filename;

    vector<string> sequences = readSequencesFromFile(filename);

    Alignment current = buildInitialAlignment(sequences);

    cout << "\nInitial alignment:\n";
    printAlignment(current, sequences);

    int currentScore = scoreAlignment(current, sequences);
    Alignment best = current;
    int bestScore = currentScore;

    vector<TabuMove> tabuList;
    const int TABU_TENURE = 5;
    const int MAX_ITERS = 50;

    cout << "\nStarting TABU SEARCH\n";
    cout << "Initial score: " << currentScore << endl;

    for (int iter = 0; iter < MAX_ITERS; ++iter) {

        auto neighbors = generateNeighborsTabu(current, sequences, tabuList);
        if (neighbors.empty()) break;

        Neighbor bestNeighbor = neighbors[0];
        for (const auto& n : neighbors)
            if (n.score > bestNeighbor.score)
                bestNeighbor = n;

        current = bestNeighbor.alignment;
        currentScore = bestNeighbor.score;

        tabuList.push_back({ bestNeighbor.row, bestNeighbor.col, TABU_TENURE });
        decreaseTabu(tabuList);

        if (currentScore > bestScore) {
            best = current;
            bestScore = currentScore;
            cout << "\nNew GLOBAL BEST (score = " << bestScore << "):\n";
            printAlignment(best, sequences);
        }
    }

    cout << "\nFinal BEST alignment:\n";
    printAlignment(best, sequences);
    cout << "Final BEST score: " << bestScore << endl;

    return 0;
}

