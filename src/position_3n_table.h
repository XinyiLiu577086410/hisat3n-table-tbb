/*
 * Copyright 2020, Yun (Leo) Zhang <imzhangyun@gmail.com>
 *
 * This file is part of HISAT-3N.
 *
 * HISAT-3N is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * HISAT-3N is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with HISAT-3N.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef POSITION_3N_TABLE_H
#define POSITION_3N_TABLE_H

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>
#include <fstream>
#include <mutex>
#include <thread>
#include <cassert>
#include "alignment_3n_table.h"
#include <oneapi/tbb.h>

// what can i say? 
using namespace std;

extern bool CG_only;
extern long long int loadingBlockSize;

/**
 * store unique information for one base information with readID, and the quality.
 */
class uniqueID
{
public:
    unsigned long long readNameID;
    bool isConverted;
    char quality;
    bool removed;

    uniqueID(unsigned long long InReadNameID,
             bool InIsConverted,
             char& InQual){
        readNameID = InReadNameID;
        isConverted = InIsConverted;
        quality = InQual;
        removed = false;
    }
};

/**
 * basic class to store reference position information
 */
class Position{
    mutex mutex_;
    static const string emptyString;
public:
    const string* chromosome; // reference chromosome name
    long long int location; // 1-based position
    char strand; // +(REF) or -(REF-RC)
    string* convertedQualities = nullptr; // each char is a mapping quality on this position for converted base.
    string* unconvertedQualities = nullptr; // each char is a mapping quality on this position for unconverted base.
    vector<uniqueID> uniqueIDs; // each value represent a readName which contributed the base information.
                              // readNameIDs is to make sure no read contribute 2 times in same position.

    void initialize() {
        chromosome = &emptyString;
        location = -1;
        strand = '?';

        if (convertedQualities != nullptr) {
            delete convertedQualities;
            convertedQualities = nullptr;
        }

        if (unconvertedQualities != nullptr) {
            delete unconvertedQualities;
            unconvertedQualities = nullptr;
        }

        vector<uniqueID>().swap(uniqueIDs);
    }

    Position(){
        initialize();
    };

    /**
     * return true if there is mapping information in this reference position.
     */
    bool empty() {
        return (  convertedQualities == nullptr ||   convertedQualities->size() == 0)
            && (unconvertedQualities == nullptr || unconvertedQualities->size() == 0);
    }

    /**
     * set the chromosome, location (position), and strand information.
     */

    void set (const string* inputChr, long long int inputLoc) {
        chromosome = inputChr;
        location = inputLoc + 1;
    }

    void set(char inputStrand) {
        strand = inputStrand;
    }

    /**
     * binary search of readNameID in readNameIDs.
     * always return a index.
     * if cannot find, return the index which has bigger value than input readNameID.
     */
    int searchReadNameID (unsigned long long&readNameID, int start, int end) {
        if (uniqueIDs.empty()) {
            return 0;
        }
        if (start <= end) {
            int middle = (start + end) / 2;
            if (uniqueIDs[middle].readNameID == readNameID) {
                return middle;
            }
            if (uniqueIDs[middle].readNameID > readNameID) {
                return searchReadNameID(readNameID, start, middle-1);
            }
            return searchReadNameID(readNameID, middle+1, end);
        }
        return start; // return the bigger one
    }


    /**
     * with a input readNameID, add it into readNameIDs.
     * if the input readNameID already exist in readNameIDs, return false.
     */
    bool appendReadNameID(PosQuality& InBase, Alignment& InAlignment) {
        int idCount = uniqueIDs.size();
        if (idCount == 0 || InAlignment.readNameID > uniqueIDs.back().readNameID) {
            uniqueIDs.emplace_back(InAlignment.readNameID, InBase.converted, InBase.qual);
            return true;
        }
        int index = searchReadNameID(InAlignment.readNameID, 0, idCount);
        if (uniqueIDs[index].readNameID == InAlignment.readNameID) {
            // if the new base is consistent with exist base's conversion status, ignore
            // otherwise, delete the exist conversion status
            if (uniqueIDs[index].removed) {
                return false;
            }
            if (uniqueIDs[index].isConverted != InBase.converted) {
                uniqueIDs[index].removed = true;
                if (uniqueIDs[index].isConverted) {
                    for (int i = 0; i < convertedQualities->size(); i++) {
                        if ((*convertedQualities)[i] == InBase.qual) {
                            convertedQualities->erase(
                                convertedQualities->begin() + i
                            );
                            return false;
                        }
                    }
                } else {
                    for (int i = 0; i < unconvertedQualities->size(); i++) {
                        if ((*unconvertedQualities)[i] == InBase.qual) {
                            unconvertedQualities->erase(
                                unconvertedQualities->begin() + i
                            );
                            return false;
                        }
                    }
                }
            }
            return false;
        } else {
            uniqueIDs.emplace(uniqueIDs.begin()+index, InAlignment.readNameID, InBase.converted, InBase.qual);
            return true;
        }
    }

    /**
     * append the SAM information into this position.
     */
    void appendBase (PosQuality& input, Alignment& a) {
        mutex_.lock();
        if (convertedQualities == nullptr) {
            convertedQualities = new string();
        }
        if (unconvertedQualities == nullptr) {
            unconvertedQualities = new string();
        }
        if (appendReadNameID(input,a)) {
            if (input.converted) {
                *convertedQualities += input.qual;
            } else {
                *unconvertedQualities += input.qual;
            }
        }
        mutex_.unlock();
    }
};

const string Position::emptyString = string("");
typedef tbb::concurrent_queue<string*> linePool_t;

/**
 * store all reference position in this class.
 */
class Positions{
public:
    vector<Position*> refPositions; // the pool of all current reference position.
    mutable vector<Position*> newRefPositions; // the pool of new reference position.
    mutable string chromosome; // current reference chromosome name.
    mutable unordered_map<string, string> chromosomeNameStore; // store the chromosome name in reference file.
    mutable long long int location; // current location (position) in reference chromosome.
    mutable char lastBase = 'X'; // the last base of reference line. this is for CG_only mode.
    vector<linePool_t> linePools; // vector of line pools for each thread
    tbb::concurrent_queue<string*> freeLinePool; // pool to store free string pointer for SAM line.
    mutable queue<Position*> freePositionPool; // pool to store free position pointer for reference position.
    mutex freePositionPoolMutex;
    tbb::concurrent_queue<Position*> outputPositionPool; // pool to store the reference position which is loaded and ready to output.
    volatile bool working;
    mutex mutex_;
    long long int refCoveredPosition; // this is the last position in reference chromosome we loaded in refPositions.
    mutable long long int newRefCoveredPosition; // this is the last position in reference chromosome we loaded in newRefPositions.
    mutable MappedFile refFile;
    vector<mutex*> workerLock; // one lock for one worker thread.
    int nThreads = 1;
    mutable ChromosomeFilePositions chromosomePos; // store the chromosome name and it's streamPos. To quickly find new chromosome in file.
    bool addedChrName = false;
    bool removedChrName = false;

    Positions(string inputRefFileName, int inputNThreads, bool inputAddedChrName, bool inputRemovedChrName) 
      : refFile(inputRefFileName),
        working(true),
        nThreads(inputNThreads),
        addedChrName(inputAddedChrName),
        removedChrName(inputRemovedChrName)
    {
        for (int i = 0; i < nThreads; i++) {
            workerLock.push_back(new mutex);
            linePools.push_back(linePool_t());
        }
        LoadChromosomeNamesPos();
    }

    ~Positions() {
        for (int i = 0; i < workerLock.size(); i++) {
            delete workerLock[i];
        }

        string* line;
        for (auto& pool : linePools) {
            while(pool.try_pop(line)) {
                delete line;
            }
        }

        Position* pos;
        while(!freePositionPool.empty()) {
            delete freePositionPool.front();
            freePositionPool.pop();
        }
    }

    bool linePoolsEmpty() {
        for (const auto& pool : linePools) {
            if (!pool.empty()) {
                return false;
            }
        }
        return true;
    }

    /**
     * get a string pointer from freeLinePool, if freeLinePool is empty, make a new string pointer.
     */
    void getFreeStringPointer(string*& newLine) {
        if (freeLinePool.try_pop(newLine)) {
            return;
        } else {
            newLine = new string();
        }
    }

    /**
     * return the line to freeLinePool
     */
    void returnLine(string* line) {
        line->clear();
        freeLinePool.push(line);
    }
    
    /**
     * get a Position pointer from freePositionPool, if freePositionPool is empty, make a new Position pointer.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    void getFreePosition(Position*& newPosition) const {
        if (!freePositionPool.empty()) {
            newPosition = freePositionPool.front();
            freePositionPool.pop();
            return;
        } else {
            newPosition = new Position();
        }
    }

    /**
     * return the position to freePositionPool.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    void returnPosition(Position* pos) {
        pos->initialize();
        freePositionPool.push(pos);
    }


    /**
     * given reference line (start with '>'), extract the chromosome information.
     * this is important when there is space in chromosome name. the SAM information only contain the first word.
     */
    string getChrName(string& inputLine) {
        string name;
        for (int i = 1; i < inputLine.size(); i++)
        {
            char c = inputLine[i];
            if (isspace(c)){
                break;
            }
            name += c;
        }

        if(removedChrName) {
            if(name.find("chr") == 0) {
                name = name.substr(3);
            }
        } else if(addedChrName) {
            if(name.find("chr") != 0) {
                name = string("chr") + name;
            }
        }
        return name;
    }


    /**
     * Scan the reference file. Record each chromosome and its position in file.
     */
    void LoadChromosomeNamesPos() {
        string line;
        while (refFile.good()) {
            refFile.getline(&line);
            if (line.front() == '>') { // this line is chromosome name
                chromosome = getChrName(line);
                chromosomeNameStore[chromosome] = chromosome;
                size_t currentPos = refFile.tellg();
                chromosomePos.append(chromosome, currentPos);
            }
        }
        chromosomePos.sort();
        chromosome.clear();
    }




    /**
     * move the position which position smaller than refCoveredPosition - loadingBlockSize, output it.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    //! Because this function calls returnPosition() 
    void moveBlockToOutput() {
        if (refPositions.empty()) {
            return;
        }
        int index;
        for (index = 0; index < refPositions.size(); index++) {
            if (refPositions[index]->location < refCoveredPosition - loadingBlockSize) {
                if (refPositions[index]->empty() || refPositions[index]->strand == '?') {
                    //! Be careful!!!
                    returnPosition(refPositions[index]);
                } else {
                    outputPositionPool.push(refPositions[index]);
                }
            } else {
                break;
            }
        }
        if (index != 0) {
            refPositions.erase(refPositions.begin(), refPositions.begin()+index);
        }
    }

    /**
     * move all the refPosition into output pool.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    //! Because this function calls returnPosition() 
    void moveAllToOutput() {
        if (refPositions.empty()) {
            return;
        }
        for (int index = 0; index < refPositions.size(); index++) {
            if (refPositions[index]->empty() || refPositions[index]->strand == '?') {
                //! Be careful!!!
                returnPosition(refPositions[index]);
            } else {
                vector<uniqueID>().swap(refPositions[index]->uniqueIDs);
                outputPositionPool.push(refPositions[index]);
            }
        }
        refPositions.clear();
    }

    /**
     * the output function for output thread.
     */
    void outputFunction(string outputFileName) {
        ostream* out_ = &cout;
        out_ = &cout;
        ofstream tableFile;
        if (!outputFileName.empty()) {
            tableFile.open(outputFileName, ios_base::out);
            out_ = &tableFile;
        }

        *out_ << "ref\tpos\tstrand\tconvertedBaseQualities\tconvertedBaseCount\tunconvertedBaseQualities\tunconvertedBaseCount\n";
        Position* pos;
        while (working) {
            if (outputPositionPool.try_pop(pos)) {
                *out_ << *( pos->chromosome ) << '\t'
                          << to_string(pos->location) << '\t'
                          << pos->strand << '\t'
                          << ( (pos->convertedQualities) ? *(pos->convertedQualities) : string() ) << '\t'
                          << to_string( (pos->convertedQualities) ? pos->convertedQualities->size() : 0 ) << '\t'
                          << ( (pos->unconvertedQualities) ? *(pos->unconvertedQualities) : string() ) << '\t'
                          << to_string( (pos->unconvertedQualities) ? pos->unconvertedQualities->size() : 0 ) << '\n';
                freePositionPoolMutex.lock();
                //! Be careful!!!
                returnPosition(pos);
                freePositionPoolMutex.unlock();
            } else {
                this_thread::sleep_for (std::chrono::microseconds(1));
            }
        }
        tableFile.close();
    }

    /**
     * get a fasta line (not header), append the bases to positions.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    //! Because this function calls getFreePosition() 
    void appendRefPosition(string& line) const {
        Position* newPos;
        // check the base one by one
        char* b;
        if (chromosomeNameStore.find(chromosome) == chromosomeNameStore.end()) {
            std::cerr << "Error: chromosome name not found in chromosomeNameStore." << std::endl;
            throw 1;
        }
        auto chromosomePtr = &chromosomeNameStore[chromosome];
        for (int i = 0; i < line.size(); i++) {
            //! Be careful!!!
            getFreePosition(newPos);
            newPos->set(chromosomePtr, location+i);
            b = &line[i];
            if (CG_only) {
                if (lastBase == 'C' && *b == 'G') {
                    // ! this could introduce a bug ?
                    if (newRefPositions.empty()) {
                        refPositions.back()->set('+');
                    } else {
                        newRefPositions.back()->set('+');
                    }
                    newPos->set('-');
                }
            } else {
                if (*b == convertFrom) {
                    newPos->set('+');
                } else if (*b == convertFromComplement) {
                    newPos->set('-');
                }
            }
            newRefPositions.push_back(newPos);
            lastBase = *b;
        }
        location += line.size();
    }
    
    /**
     * initially load reference sequence for 2 million bp
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    //! Because this function calls appendRefPosition(), which calls getFreePosition() 
    void loadNewChromosome(string targetChromosome) const {
        refFile.clear();
        newRefPositions.clear();
        // find the start position in file based on chromosome name.
        size_t startPos = chromosomePos.getChromosomePosInRefFile(targetChromosome);
        chromosome = targetChromosome;
        refFile.seekg(startPos);
        newRefCoveredPosition = 2 * loadingBlockSize;
        string line;
        lastBase = 'X';
        location = 0;
        while (refFile.good()) {
            refFile.getline(&line);
            if (line.front() == '>') { // this line is chromosome name
                return; // meet next chromosome, return it.
            } else {
                if (line.empty()) { continue; }
                // change all base to upper case
                for (int i = 0; i < line.size(); i++) {
                    line[i] = toupper(line[i]);
                }
                appendRefPosition(line);
                if (location >= newRefCoveredPosition) {
                    return;
                }
            }
        }
    }

    /**
     * load more Position (loadingBlockSize bp) to positions
     * if we meet next chromosome, return false. Else, return ture.
     */
    //! Must freePositionPoolMutex.lock() before calling this function.
    //! Because this function calls appendRefPosition(), which calls getFreePosition() 
    void loadMore() const {
        newRefPositions.clear();
        newRefCoveredPosition = refCoveredPosition + loadingBlockSize;
        string line;
        while (refFile.good()) {
            refFile.getline(&line);
            if (line.front() == '>') { // meet next chromosome, return.
                return ;
            } else {
                if (line.empty()) { continue; }

                // change all base to upper case
                for (int i = 0; i < line.size(); i++) {
                    line[i] = toupper(line[i]);
                }

                appendRefPosition(line);
                if (location >= newRefCoveredPosition) {
                    return ;
                }
            }
        }
    }

    void appendNewRefPositionsToRefPositions() {
        // for (int i = 0; i < newRefPositions.size(); i++) {
        //     refPositions.push_back(newRefPositions[i]);
        // }
        #ifdef __cpp_lib_containers_ranges
            refPositions.append_range(newRefPositions.begin(), newRefPositions.end());
        #else
            refPositions.insert(refPositions.end(), 
                                newRefPositions.cbegin(), 
                                newRefPositions.cend());
        #endif
        refCoveredPosition = newRefCoveredPosition;
    }

    /**
     * given the target Position output the corresponding position index in refPositions.
     */
    int getIndex(long long int &targetPos) {
        int firstPos = refPositions[0]->location;
        return targetPos - firstPos;
    }

    /**
     * add position information from Alignment into ref position.
     */
    void appendPositions(Alignment& newAlignment) {
        if (!newAlignment.mapped || newAlignment.bases.empty()) {
            return;
        }
        long long int startPos = newAlignment.location; // 1-based position
        // find the first reference position in pool.
        int index = getIndex(newAlignment.location);

        for (int i = 0; i < newAlignment.sequence.size(); i++) {
            PosQuality* b = &newAlignment.bases[i];
            if (b->remove) {
                continue;
            }

            Position* pos = refPositions[index+b->refPos];
            assert (pos->location == startPos + b->refPos);

            if (pos->strand == '?') {
                // this is for CG-only mode. read has a 'C' or 'G' but not 'CG'.
                continue;
            }
            pos->appendBase(newAlignment.bases[i], newAlignment);
        }
    }

    /**
     * this is the working function.
     * it take the SAM line from linePool, parse it.
     */
    void append(int threadID) {
        string* line;
        Alignment newAlignment;

        while (working) {
            workerLock[threadID]->lock();
            if(!linePools[threadID].try_pop(line)) {
                workerLock[threadID]->unlock();
                this_thread::sleep_for (std::chrono::nanoseconds(200));
                continue;
            }
            while (refPositions.empty()) {
                this_thread::sleep_for (std::chrono::microseconds(1));
            }
            newAlignment.parse(line);
            returnLine(line);
            appendPositions(newAlignment);
            workerLock[threadID]->unlock();
        }
    }
   
    /**
     * if we can go through all the workerLock, that means no worker is appending new position.
     * lxy : this is rediculous,,,,
     */
    void appendingFinished() {
        for (int i = 0; i < nThreads; i++) {
            workerLock[i]->lock();
            workerLock[i]->unlock();
        }
    }

};

#endif //POSITION_3N_TABLE_H
