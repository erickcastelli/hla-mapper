//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br
// Contributions from code on the web


#include <iostream>
#include <string>
#include <map>
#include <vector>
#include <set>
#include <fstream>
#include <mutex>
#include <filesystem>
#include <cctype>
#include <sstream>
#include <algorithm>
#include <random>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <sys/stat.h>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include "external.hpp"
#include "functions.hpp"
#include "customize.hpp"
#include "ThreadPool.hpp"

namespace fs = filesystem;
using namespace std;


#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

void filterAndRewriteVcf(const std::string& inputVcfPath,
                         const std::string& outputVcfPath,
                         const std::string& ploidyTxtPath) {
    auto split = [](const std::string& s, char delim) -> std::vector<std::string> {
        std::vector<std::string> tokens;
        std::stringstream ss(s);
        std::string item;
        while (std::getline(ss, item, delim)) {
            tokens.push_back(item);
        }
        if (!s.empty() && s.back() == delim) {
            tokens.push_back("");
        }
        return tokens;
    };

    auto join = [](const std::vector<std::string>& v, char delim) -> std::string {
        std::string res;
        for (size_t i = 0; i < v.size(); ++i) {
            if (i > 0) res += delim;
            res += v[i];
        }
        return res;
    };

    auto renameSample = [](const std::string& name) -> std::string {
        if (name.rfind("ref_", 0) != 0) {
            return name;
        }
        std::string renamed = name;
        int underscoreCount = 0;
        for (char& c : renamed) {
            if (c == '_') {
                ++underscoreCount;
                if (underscoreCount == 2) {
                    c = '*';
                } else if (underscoreCount > 2) {
                    c = ':';
                }
            }
        }
        return renamed;
    };

    auto parseGtAlleles = [](const std::string& gt) -> std::vector<int> {
        std::vector<int> alleles;
        std::string current;
        for (char c : gt) {
            if (c == '/' || c == '|') {
                if (!current.empty()) {
                    alleles.push_back(std::stoi(current));
                    current.clear();
                }
            } else {
                current += c;
            }
        }
        if (!current.empty()) {
            alleles.push_back(std::stoi(current));
        }
        return alleles;
    };

    auto cleanAd = [&split, &join](const std::string& adStr) -> std::string {
        if (adStr == "." || adStr.empty()) return "0";
        std::vector<std::string> parts = split(adStr, ',');
        for (std::string& p : parts) {
            if (p == "." || p.empty()) {
                p = "0";
            }
        }
        return join(parts, ',');
    };

    std::ifstream ploidyFile(ploidyTxtPath);
    if (!ploidyFile.is_open()) {
        throw std::runtime_error("Cannot open ploidy file: " + ploidyTxtPath);
    }

    std::unordered_map<std::string, int> samplePloidy;
    std::string line;
    while (std::getline(ploidyFile, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string sampleName;
        int ploidy = 0;
        if (iss >> sampleName >> ploidy) {
            samplePloidy[sampleName] = ploidy;
        }
    }
    ploidyFile.close();

    std::ifstream inVcf(inputVcfPath);
    if (!inVcf.is_open()) {
        throw std::runtime_error("Cannot open input VCF: " + inputVcfPath);
    }

    std::ofstream outVcf(outputVcfPath);
    if (!outVcf.is_open()) {
        throw std::runtime_error("Cannot open output VCF: " + outputVcfPath);
    }

    std::vector<int> colPloidy;

    while (std::getline(inVcf, line)) {
        if (line.empty()) continue;

        if (line.rfind("##", 0) == 0) {
            outVcf << line << "\n";
            continue;
        }

        if (line.rfind("#CHROM", 0) == 0) {
            std::vector<std::string> cols = split(line, '\t');
            for (size_t i = 9; i < cols.size(); ++i) {
                std::string transformedName = renameSample(cols[i]);
                auto it = samplePloidy.find(transformedName);
                if (it == samplePloidy.end()) {
                    throw std::runtime_error("Sample missing in ploidy file: " + transformedName);
                }
                colPloidy.push_back(it->second);
                cols[i] = transformedName;
            }
            outVcf << join(cols, '\t') << "\n";
            continue;
        }

        std::vector<std::string> cols = split(line, '\t');
        if (cols.size() < 9) continue;

        std::vector<std::string> fmtTags = split(cols[8], ':');
        int gtIdx = -1, dpIdx = -1, adIdx = -1;
        for (int i = 0; i < static_cast<int>(fmtTags.size()); ++i) {
            if (fmtTags[i] == "GT") gtIdx = i;
            else if (fmtTags[i] == "DP") dpIdx = i;
            else if (fmtTags[i] == "AD") adIdx = i;
        }

        cols[8] = "GT:DP:AD";

        for (size_t i = 9; i < cols.size(); ++i) {
            int ploidy = colPloidy[i - 9];
            std::vector<std::string> sampleVals = split(cols[i], ':');

            auto getVal = [&](int idx) -> std::string {
                return (idx >= 0 && idx < static_cast<int>(sampleVals.size())) ? sampleVals[idx] : ".";
            };

            std::string gt = getVal(gtIdx);
            std::string dp = getVal(dpIdx);
            std::string ad = getVal(adIdx);

            if (ploidy == 1) {
                if (gt.find('.') != std::string::npos) {
                    gt = ".";
                    ad = cleanAd(ad);
                } else {
                    std::vector<int> calledAlleles = parseGtAlleles(gt);
                    std::vector<std::string> adTokens =
                        (ad == "." || ad.empty()) ? std::vector<std::string>{} : split(ad, ',');

                    std::vector<int> adNums(adTokens.size(), 0);
                    for (size_t k = 0; k < adTokens.size(); ++k) {
                        if (adTokens[k] != "." && !adTokens[k].empty()) {
                            adNums[k] = std::stoi(adTokens[k]);
                        }
                    }

                    int bestAllele = calledAlleles.empty() ? 0 : calledAlleles[0];
                    int maxDepth = -1;
                    for (int allele : calledAlleles) {
                        int depth = (allele >= 0 && allele < static_cast<int>(adNums.size()))
                                        ? adNums[allele]
                                        : 0;
                        if (depth > maxDepth) {
                            maxDepth = depth;
                            bestAllele = allele;
                        }
                    }

                    int finalDepth = (maxDepth < 0) ? 0 : maxDepth;
                    gt = std::to_string(bestAllele);
                    ad = std::to_string(finalDepth);
                    if (dp != "." && !dp.empty()) {
                        dp = std::to_string(finalDepth);
                    }
                }
            } else {
                ad = cleanAd(ad);
            }

            cols[i] = gt + ":" + dp + ":" + ad;
        }

        outVcf << join(cols, '\t') << "\n";
    }
}


int get_percentile_threshold(std::map<int,int> depth_values, double percentile = 95.0) {
    
	if (depth_values.empty()) {
        return 0;
    }

	vector <int> list_of_values;
	for (auto item : depth_values)
	{
		list_of_values.push_back(item.second);
	}

	size_t rank = static_cast<size_t>(std::ceil((percentile / 100.0) * list_of_values.size()));
    size_t target_index = (rank == 0) ? 0 : rank - 1;

    if (target_index >= list_of_values.size()) {
        target_index = list_of_values.size() - 1;
    }

    std::nth_element(list_of_values.begin(), list_of_values.begin() + target_index, list_of_values.end());
    return list_of_values[target_index];
}



int get_percentile_threshold_vector(std::vector<int> list_of_values, double percentile = 95.0) {

	if (list_of_values.empty()) {
        return 0; 
    }

	size_t rank = static_cast<size_t>(std::ceil((percentile / 100.0) * list_of_values.size()));
    size_t target_index = (rank == 0) ? 0 : rank - 1;

    if (target_index >= list_of_values.size()) {
        target_index = list_of_values.size() - 1;
    }

    std::nth_element(list_of_values.begin(), list_of_values.begin() + target_index, list_of_values.end());
    return list_of_values[target_index];
}



map <int,int> exome_thresholds(std::map<int,int> depth_values) {

	map <int,int> return_data;

	for (auto item : depth_values)
	{
		int pos = item.first;
		int start = 0;
		for (int a = (pos - 100); a <= pos; a++)
		{
			if (depth_values.find(a) != depth_values.end()) {start = a; break;}
		}
		int end = start + 200;

		vector <int> values;
		for (int a = start; a <= end; a++)
		{
			if (depth_values.find(a) != depth_values.end())
			{
				values.push_back(depth_values[a]);
			}
		}
		return_data[pos] = get_percentile_threshold_vector(values,95.0);
	}
	return return_data;
}



std::vector<fs::path> getTxtFiles(const fs::path& rootDir) {
    std::vector<fs::path> txtFiles;

    for (const auto& subEntry : fs::directory_iterator(rootDir)) {
        if (!subEntry.is_directory()) continue;

        for (const auto& fileEntry : fs::directory_iterator(subEntry)) {
            if (fileEntry.is_regular_file() && fileEntry.path().extension() == ".txt") {
                txtFiles.push_back(fs::absolute(fileEntry.path()));
            }
        }
    }
    return txtFiles;
}




bool combineFiles(const std::vector<fs::path>& files, const fs::path& outputFile) {
    if (files.empty()) {
        std::cerr << "No files to combine.\n";
        return false;
    }

    std::ofstream out(outputFile);
    if (!out.is_open()) {
        std::cerr << "Could not open output file: " << outputFile << "\n";
        return false;
    }

    std::string header;
    bool headerWritten = false;

    for (const auto& filePath : files) {
        std::ifstream in(filePath);
        if (!in.is_open()) {
            std::cerr << "Warning: Could not open file: " << filePath << "\n";
            continue;
        }

        std::string firstLine;
        if (!std::getline(in, firstLine)) continue; 

        if (!headerWritten) {
            header = firstLine;
            out << header << "\n";
            headerWritten = true;
        }

        std::string line;
        while (std::getline(in, line)) {
            out << line << "\n";
        }
    }

    return true;
}





struct Allele {
    std::string full;           // Full allele string
    std::string prefix;         // First three fields (or less if not available)
    std::string fourthField;    // Fourth field (if exists)
    int fieldCount;             // Number of fields in the allele
    
    Allele(const std::string& alleleStr) : full(alleleStr), fieldCount(0), fourthField("") {
        size_t colonCount = std::count(alleleStr.begin(), alleleStr.end(), ':');
        fieldCount = colonCount + 1; // Fields = colons + 1
        
        if (colonCount < 2) {
            prefix = alleleStr;
            fourthField = "";
        }
        else if (colonCount == 2) {
            prefix = alleleStr;
            fourthField = "";
        }
        else {
            size_t count = 0;
            size_t pos = 0;
            size_t lastPos = 0;
            
            while (count < 3 && (pos = alleleStr.find(':', lastPos)) != std::string::npos) {
                count++;
                lastPos = pos + 1;
            }
            
            prefix = alleleStr.substr(0, lastPos - 1);
            
            size_t nextColon = alleleStr.find(':', lastPos);
            if (nextColon != std::string::npos) {
                fourthField = alleleStr.substr(lastPos, nextColon - lastPos);
            } else {
                fourthField = alleleStr.substr(lastPos);
            }
        }
    }
    
    std::string getGroupKey() const {
        return prefix;
    }
};





struct AlleleGroup {
    std::string baseAllele; 
    std::set<std::string> fourthFields; 
    bool hasMultipleFields; 
    
    AlleleGroup() : hasMultipleFields(false) {}  // Default constructor
    AlleleGroup(const std::string& base) : baseAllele(base), hasMultipleFields(false) {}
    
    std::string toString() const {
        if (!hasMultipleFields || fourthFields.empty()) {
            return baseAllele;
        }
        
        std::vector<std::pair<int, std::string>> sortedFields;
        for (const auto& field : fourthFields) {
            try {
                int num = std::stoi(field);
                sortedFields.push_back({num, field});
            } catch (...) {
                sortedFields.push_back({999999, field});
            }
        }
        
        std::sort(sortedFields.begin(), sortedFields.end());
        
        std::string result = baseAllele + ":";
        for (size_t i = 0; i < sortedFields.size(); i++) {
            if (i > 0) result += "/";
            result += sortedFields[i].second;
        }
        
        return result;
    }
};



std::vector<std::string> split(const std::string& str, char delimiter) {
    std::vector<std::string> tokens;
    std::stringstream ss(str);
    std::string token;
    
    while (std::getline(ss, token, delimiter)) {
        if (!token.empty()) {
            tokens.push_back(token);
        }
    }
    
    return tokens;
}



std::string aggregateHLAAlleles(const std::string& input) {
    std::vector<std::string> combinations = split(input, ';');
    
    std::map<std::string, std::map<int, AlleleGroup>> uniquePatterns;
    
    for (const auto& combination : combinations) {
        std::vector<std::string> alleles = split(combination, '+');
        
        std::vector<std::string> groupKeys;
        std::map<int, AlleleGroup> positionGroups;
        
        for (size_t i = 0; i < alleles.size(); i++) {
            Allele allele(alleles[i]);
            std::string groupKey = allele.getGroupKey();
            groupKeys.push_back(groupKey);
            
            positionGroups[i] = AlleleGroup(groupKey);
            
            if (allele.fieldCount >= 4 && !allele.fourthField.empty()) {
                positionGroups[i].fourthFields.insert(allele.fourthField);
                positionGroups[i].hasMultipleFields = true;
            }
        }
        
        std::vector<std::string> sortedKeys = groupKeys;
        std::sort(sortedKeys.begin(), sortedKeys.end());
        std::string patternKey;
        for (const auto& key : sortedKeys) {
            if (!patternKey.empty()) patternKey += "+";
            patternKey += key;
        }
        
        if (uniquePatterns.find(patternKey) == uniquePatterns.end()) {
            uniquePatterns[patternKey] = positionGroups;
        } else {
            auto& existingGroups = uniquePatterns[patternKey];
            for (auto& [pos, group] : positionGroups) {
                if (existingGroups.find(pos) != existingGroups.end()) {
                    if (group.hasMultipleFields) {
                        existingGroups[pos].fourthFields.insert(
                            group.fourthFields.begin(), 
                            group.fourthFields.end()
                        );
                        existingGroups[pos].hasMultipleFields = true;
                    }
                } else {
                    existingGroups[pos] = group;
                }
            }
        }
    }
    
    std::vector<std::string> outputCombinations;
    
    for (const auto& [pattern, positionGroups] : uniquePatterns) {
        std::string combinationStr;
        
        for (const auto& [pos, group] : positionGroups) {
            if (pos > 0) combinationStr += "+";
            combinationStr += group.toString();
        }
        
        outputCombinations.push_back(combinationStr);
    }
    
    std::sort(outputCombinations.begin(), outputCombinations.end());
    
    std::string result;
    for (size_t i = 0; i < outputCombinations.size(); i++) {
        if (i > 0) result += ";";
        result += outputCombinations[i];
    }
    
    return result;
}






unordered_map<string, string> loadFasta(const string &filename) {
    unordered_map<string, string> ref;
    ifstream fasta(filename);
    string line, current_ref;
    while (getline(fasta, line)) {
        if (line[0] == '>') {
            current_ref = line.substr(1);
            ref[current_ref] = "";
        } else {
            ref[current_ref] += line;
        }
    }
    return ref;
}



string processPileup(const string &pileupFile, const unordered_map<string, string> &refSeqs,
                   int min_base_quality, int max_mismatches) {
    ifstream pileup(pileupFile);
    string line;
	string data;

    while (getline(pileup, line)) {
        istringstream ss(line);
        string chrom;
        int pos;
        char ref_base;
        int read_count;
        string read_bases, base_quals;

        ss >> chrom >> pos >> ref_base >> read_count >> read_bases >> base_quals;

        int ref_count = 0, alt_count = 0;

        int bq_index = 0;
        for (size_t i = 0; i < read_bases.size(); ++i) {
            char c = read_bases[i];

            if (c == '^') { i++; continue; } 
            if (c == '$') continue; 

            int qual = base_quals[bq_index++] - 33;
            if (qual < min_base_quality) continue;

            if (c == '.' || c == ',') {
                ref_count++;
            } else if (c == '+' || c == '-') {
                // skip InDel
                int indel_len = 0;
                i++;
                while (isdigit(read_bases[i])) {
                    indel_len = indel_len * 10 + (read_bases[i++] - '0');
                }
                i += indel_len - 1;
                alt_count++;
            } else {
                alt_count++; 
            }
        }

        char true_ref = refSeqs.at(chrom)[pos - 1];
		if (std::islower(true_ref)) {
				ref_count = 0;
				alt_count = 0;
			} 
		data.append(chrom + "\t" + to_string(pos) +"\t" + true_ref +"\t" + to_string(ref_count) +"\t" + to_string(alt_count) + "\n");
    }
	return data;
}




string v_ref;
string v_resources;
mutex mtx_genotype;
int motif_select_size = 25;


void main_genotype() {
   
    int v_check = 0;
    if (v_output != "") {v_check = 1;}
 
    if (((v_db == "") || (v_check == 0)))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::genotype";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        
        help_message (screen_size, 0,   "Goal:      Perform HLA allele calling and variant analysis from aligned reads.", 1, v_quiet);
        help_message (screen_size, 0,   "           Use SNP/haplotype-based algorithm to determine the best-matching", 1, v_quiet);
        help_message (screen_size, 0,   "           HLA alleles at each locus for each sample, integrating sequence", 1, v_quiet);
        help_message (screen_size, 0,   "           variation, coverage depth, and inferred haplotypes to,", 1, v_quiet);
        help_message (screen_size, 0,   "           generate high-confidence genotype assignments.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);        
        
        v_message = "Usage:     hla-mapper genotype -output output_folder <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Usage:     hla-mapper genotype --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "Input options:", 1, v_quiet);
        screen_message (screen_size, 2, "-output     [STRING]   Output directory (same as used with hla-mapper map)", 1, v_quiet);
        help_message (screen_size, 2,   "                       Directory containing mapped data from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper map run. The function will automatically", 1, v_quiet);
        help_message (screen_size, 2,   "                       locate the /map subdirectory within this path and", 1, v_quiet);
        help_message (screen_size, 2,   "                       process all BAM files found within this directory.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "", 1, v_quiet);
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "-threads    [INTEGER]  Number of processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper auto-detects available CPU cores and", 1, v_quiet);
        help_message (screen_size, 2,   "                       assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-target     [STRING]   Target genes (e.g., HLA-G,HLA-E) [default: all]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Comma-separated list of specific HLA genes to analyze.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Use exact gene names with no spaces between entries.", 1, v_quiet);
        help_message (screen_size, 2,   "                       If not specified, processes all detected HLA genes.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


		screen_message (screen_size, 2, "-custom     [STRING]   Use customized data from a different dataset", 1, v_quiet);
        help_message (screen_size, 2,   "                       Full path to /customize folder from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper customize run on compatible dataset.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Use only when datasets share", 1, v_quiet);
        help_message (screen_size, 2,   "                       identical characteristics: same capture kit (WES),", 1, v_quiet);
        help_message (screen_size, 2,   "                       amplicon design, sequencing platform, and chemistry.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Automatically enables --customized flag.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

		screen_message (screen_size, 2, "-downsample [INTEGER]  Reduce read depth before genotyping [default: " + to_string(downsampling) + "]" , 1, v_quiet);
        help_message (screen_size, 2,   "                       For high-coverage samples, randomly subsamples reads", 1, v_quiet);
        help_message (screen_size, 2,   "                       to this maximum depth per position to accelerate", 1, v_quiet);
        help_message (screen_size, 2,   "                       analysis while maintaining genotyping accuracy.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

/*
        screen_message (screen_size, 2, "-model [STRING]        Clair3 model to use with --clair3", 1, v_quiet);
        help_message (screen_size, 2,   "                       Specify the full path to the Clair3 model directory.", 1, v_quiet);
        help_message (screen_size, 2,   "                       We recommend r1041_e82_400bps_sup_v500.", 1, v_quiet);
		
*/
        help_message (screen_size, 2,   "", 1, v_quiet);

		
		screen_message (screen_size, 2, "--customized           Use BED and motifs from the customize function", 1, v_quiet);
        help_message (screen_size, 2,   "                       Apply customized reference regions and variant motifs", 1, v_quiet);
        help_message (screen_size, 2,   "                       generated by hla-mapper customize. Improves accuracy", 1, v_quiet);
        help_message (screen_size, 2,   "                       for WES and amplicon data by focusing on reliably", 1, v_quiet);
        help_message (screen_size, 2,   "                       sequenced positions.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
/*
        screen_message (screen_size, 2, "--clair3               Use Clair3 instead of Freebayes (ONT only, very slow!)", 1, v_quiet);
        help_message (screen_size, 2,   "                       Use Clair3 instead of Freebayes for SNP calling,", 1, v_quiet);
        help_message (screen_size, 2,   "                       May improve accuracy for certain allele combinations", 1, v_quiet);
        help_message (screen_size, 2,   "                       while reducing it for others.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Significantly increases computational time and resource", 1, v_quiet);
        help_message (screen_size, 2,   "                       consumption. Automatically enables --nanopore. ", 1, v_quiet);
        help_message (screen_size, 2,   "                       Requires additional storage. ", 1, v_quiet);
        help_message (screen_size, 2,   "                       Use only when necessary. ", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
*/

		screen_message (screen_size, 2, "--full                 Include introns and UTR regions in genotyping", 1, v_quiet);
        help_message (screen_size, 2,   "                       intronic and untranslated regions. Enables 4-field", 1, v_quiet);
        help_message (screen_size, 2,   "                       HLA allele resolution by incorporating non-coding", 1, v_quiet);
        help_message (screen_size, 2,   "                       polymorphisms. Increases computational time. ", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--secondary            Use reads marked as secondary (not recommended)", 1, v_quiet);
        help_message (screen_size, 2,   "                       Include secondary alignments in genotyping analysis.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Not recommended because secondary alignments often", 1, v_quiet);
        help_message (screen_size, 2,   "                       represent cross-mapped reads from homologous HLA", 1, v_quiet);
        help_message (screen_size, 2,   "                       rgenes, which can introduce genotyping errors.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--plots                Generate depth visualization plots", 1, v_quiet);
        help_message (screen_size, 2,   "                       Create read depth plots across detected allele calls. ", 1, v_quiet);
        help_message (screen_size, 2,   "                       for quality assessment. Useful for resolving", 1, v_quiet);
        help_message (screen_size, 2,   "                       ambiguous genotypes and identifying haplotype-specific", 1, v_quiet);
        help_message (screen_size, 2,   "                       variants. Significantly increases processing time.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--help                 Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet                Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                       Disables progress messages and verbose logging.", 1, v_quiet);

        screen_message (screen_size, 2, "", 1, v_quiet);

        screen_message (screen_size, 0, "Sequencing platform (if different from Illumina WGS):", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--exome                Whole Exome sequencing (WES) data", 1, v_quiet);
        help_message (screen_size, 2,   "                       For Illumina whole-exome capture sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

		screen_message (screen_size, 2, "--nanopore             Oxford Nanopore long-read data", 1, v_quiet);
        help_message (screen_size, 2,   "                       For Oxford Nanopore (ONT) R10.4.1+ long-read data.", 1, v_quiet);
        help_message (screen_size, 2,   "                       R9.4.1 and earlier chemistry versions not supported.", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);


 //       screen_message (screen_size, 2, "-regions    [STRING]   folder with alternative BED files - see manual", 1, v_quiet);
//        screen_message (screen_size, 2, "-alleles    [INTEGER]  number of alleles to be tested for each sample [" + to_string(v_alleles) + "]" , 1, v_quiet);
//        screen_message (screen_size, 2, "--cds           genotype only the CDS [default]", 1, v_quiet);
//        screen_message (screen_size, 2, "--exons         genotype all exons", 1, v_quiet);
//        screen_message (screen_size, 2, "--nopolyphase   skip phasing tri/tetraploids", 1, v_quiet);
//        screen_message (screen_size, 2, "--two_copies    force two copies", 1, v_quiet);
//        screen_message (screen_size, 2, "--update_calls  keep current VCF and update allele calls", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        return;
    }
  



	if (v_full == 1) {v_cds = 0; v_exons = 0;}
	if (v_cds == 1) {v_full = 0; v_exons = 0;}
	if (v_exons == 1) {v_full = 0; v_cds = 0;}

    int precheck = 1;
    



	// checking database
	debug_message("Checking database - start");
    string v_db_info = v_db + "/db_dna.info";
    boost::replace_all(v_db_info, "\\ ", " ");
    if (! fileExists(v_db_info))
    {
        v_message = "There is something wrong with the database.";
        cout << v_message << endl;
        warnings.push_back (v_message);
        precheck = 0;
    }

 
    ifstream file_db(v_db_info.c_str());
    int db_version_ok = 0;
    for( std::string line; getline( file_db, line ); )
    {
        if (line == dbengine) {
            db_version_ok = 1;
            continue;
        }
        vector<string> db_data;
        boost::split(db_data,line,boost::is_any_of(","));
        if (db_data[0] == "GENE")
        {
            if (db_data.size() < 3) {warnings.push_back("There is something wrong with this hla-mapper database."); db_version_ok = 0; continue;}
			
			if (db_data[1] == "TAP") {v_genes = v_genes + "TAP1,TAP2,";}
			if (db_data[1] == "HLA-DM") {v_genes = v_genes + "HLA-DMA,HLA-DMB,";}
			if (db_data[1] == "HLA-DPAB1") {v_genes = v_genes + "HLA-DPA1,HLA-DPB1,";}
			
			v_genes = v_genes + db_data[1] + ",";

			vector <string> sub;
			boost::split(sub,db_data[2],boost::is_any_of(":"));
            chr_hg38[db_data[1]] = sub[0];
			string positions = sub[1];
			boost::split(sub,positions,boost::is_any_of("-"));
            gene_opt_start[db_data[1]] = stoi(sub[0]);
            gene_opt_end[db_data[1]] = stoi(sub[1]);
            chr_size_hg38[db_data[1]] = db_data[4];
            gene_adj[db_data[1]] = db_data[5];
        }
    }
    file_db.close();
    

    
    if (db_version_ok == 0) {
        v_message = "There is something wrong with the database.";
        warnings.push_back (v_message);
        precheck = 0;
    }
    
   debug_message("Checking database - done");








    debug_message("Checking output - start");
    
    if (v_output == "") {
        v_message = "You must indicate a valid output folder.";
        warnings.push_back (v_message);
        v_message = "The output folder should be the same used with 'map'.";
        warnings.push_back (v_message);
        precheck = 0;
    }



    if ((! fileExists(v_output)) || (! fileExists(v_output + "/map")))
    {
        v_message = "You must indicate a valid output folder.";
        warnings.push_back (v_message);
        v_message = "The output folder should be the same used with 'map'.";
        warnings.push_back (v_message);
        precheck = 0;
    }
    
    debug_message("Checking output - done");



    

    debug_message("Checking hg38 - start");
    v_ref = v_db + "/reference/hg38/hg38_sub.fasta";
    if (! fileExists(v_ref))
    {
        v_message = "There is something wrong with this database!";
        warnings.push_back (v_message);
        precheck = 0;
    }
    debug_message("Checking hg38 - done");


	
	map <int,string> freebayes_parameters_map;
	string paramfile = v_db + "/genotype/freebayes_parameters.txt";
	if (! fileExists(paramfile)) {
		v_message = "There is something wrong with the database.";
        warnings.push_back (v_message);
        precheck = 0;
	}
	ifstream param (paramfile .c_str());
	for( std::string line; getline(  param, line ); )
	{
		if (line == "") {continue;}
		vector <string> data;
		boost::split(data,line,boost::is_any_of("\t"));
		if (data[0] == "default") {freebayes_parameters = data[3]; continue;}
		for (int a = stoi(data[1]); a <= stoi(data[2]); a++)
		{
			freebayes_parameters_map[a] = data[3];
		}
	}
	param.close();



	if (v_custom_path != "")
	{

		if (! fileExists(v_custom_path)) {
			v_message = "Invalid /customize folder.";
			warnings.push_back (v_message);
			v_db = "";
			main_genotype();
			return;
		}

		int valid = 0;
		for (const auto & entry : fs::directory_iterator(v_custom_path))
		{
			string extension = entry.path().extension().string();
			if (extension == ".bed") {valid++;}
		}

		if (valid == 0)
		{
			v_message = "Invalid /customize folder.";
			warnings.push_back (v_message);
			v_db = "";
			main_genotype();
			return;
		}

		if (fileExists(v_output + "/customize"))
		{
			v_message = "The output folder contains /customize.";
			warnings.push_back (v_message);
			v_db = "";
			main_genotype();
			return;
		}

		v_command = "cp -r -f " + v_custom_path + " " + v_output + "/customize/";
		string out = GetStdoutFromCommand(v_command); 

		if (! fileExists(v_output + "/customize"))
		{
			v_message = "Something wen't wrong.";
			warnings.push_back (v_message);
			v_db = "";
			main_genotype();
			return;
		}

		v_customize = 1;
	}


	if (precheck == 0){ v_db = ""; main_genotype();return; }
	

  
  

    debug_message("Creating output structure - start");

    // Creating output structure
	string cmd = "mkdir " + v_output;
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output + "/genotype/";
	GetStdoutFromCommand(cmd.c_str());
    string v_output_adjusted = "";
	
    if (v_cds == 1)
    {
        cmd = "mkdir " + v_output + "/genotype/cds/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/genotype/cds/";
    }
	
	if (v_exons == 1)
    {
        cmd = "mkdir " + v_output + "/genotype/exons/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/genotype/exons/";
    }
    
    if (v_full == 1)
	{
        cmd = "mkdir " + v_output + "/genotype/full/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/genotype/full/";
    }

	if (v_customize == 1)
	{
        cmd = "mkdir " + v_output + "/genotype/customized/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/genotype/customized/";
    }
	
    v_resources = v_db + "/genotype/";
    int include_sec = 0;

    debug_message("Creating output structure - done");






    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::genotype";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Threads:   " + v_threads;
    screen_message (screen_size, 0, v_message, 1, v_quiet);



	
	if (v_customize == 0)
	{
		if (fileExists(v_output + "/customize"))
		{

			cout << "Attention: Customized data from 'hla-mapper customize' is available." << endl;
			cout << "           Using --customized may improve genotyping accuracy for your" << endl;
			cout << "           specific sequencing platform and dataset characteristics." << endl;
			cout << "           Proceeding with standard configuration." << endl;
		}
	}


	if (v_customize == 1)
	{
		if (! fileExists(v_output + "/customize"))
		{
			cout << "Attention: There are no customized BED and motif data" << endl;
			cout << "           Running 'customize' in quiet mode ..." << endl;
			int original_quiet = v_quiet;
			v_quiet = 1;
			main_customize();
			v_quiet = original_quiet;
		}
			v_cds = 0;
			v_full = 0;
			v_exons = 0;
	}




	
	if (v_cds == 1) {
		v_message = "Mode:      only CDS";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}
	if (v_full == 1) {
		v_message = "Mode:      full genotype";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}
	if (v_exons == 1) {
		v_message = "Mode:      all exons";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}
	if (v_customize == 1) {
		v_message = "Mode:      customized";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}

	

	
	
	debug_message("Checking targets - start");
    map <string,int> targets;
    if (v_target != "")
    {
        if (v_full == 1) {
			size_t found = v_target.find("HLA-DRB1");
			if (found != std::string::npos) {
						v_message = "Full mode is not available for HLA-DRB1";
						warnings.push_back(v_message);
						return;
			} 
		}
		
		vector <string> sub;
        boost::replace_all(v_target, " ", "");
        boost::replace_all(v_target, ",,", ",");
        boost::split(sub,v_target,boost::is_any_of(","));
        for (auto item : sub) {
			if (item == ""){continue;} 
			string v_db_genotype_test = v_db + "/genotype/known_sequences/" + item;
			boost::replace_all(v_db_genotype_test, "\\ ", " ");
			if (! fileExists(v_db_genotype_test))
			{
				    v_message = "Unknown target or target not available for genotyping: " + item;
					warnings.push_back(v_message);
					return;
			}
			targets[item] = 1;
		}
    }
    debug_message("Checking targets - done");
    
	
	
	
	
	
    // Loading Copy Numbers
	
	debug_message("Loading copy numbers - start");
    v_message = " > Loading copy numbers if available";
    screen_message (screen_size, 0, v_message, 0, v_quiet);

    map <pair<string,string>,string> copynumber;
    string copyfilesource = v_output + "/ncopy/copy_numbers.txt";

	int use_copy_number = 0;
    if (! fileExists(copyfilesource))
    {
		v_message = " > Assuming two copies per gene ...";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
      
    map <string,int> failed_samples;
    map <string,int> highcp;
	if (fileExists(copyfilesource))
    {
		use_copy_number = 1;
		ifstream copyfile (copyfilesource .c_str());
		for( std::string line; getline( copyfile, line ); )
		{
			if (line == "") {continue;}
			if (line.find("COPY_NUMBER") != std::string::npos) {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			pair <string,string> k;
			k = make_pair(data[0],data[1]);
			boost::replace_all(data[2], "+", "");
			if (data[2] == "NA")
			{
				failed_samples[data[0]] = 1;
				continue;
			}
		
			string cpcheck = data[2];
			copynumber[k] = cpcheck;
			if (highcp[data[1]] < stoi(cpcheck)) {highcp[data[1]] = stoi(cpcheck);}
		}
		copyfile.close();
		debug_message("Loading copy numbers - done");
		v_message = " > Loading copy numbers - done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	
    
	

	

	
	
	
	   
	// Loading BAM list	
    debug_message("Loading bams - start");
	vector <string> filedb;
	map <string,string> filepaths;
	string path_map = v_output + "/map/";
    v_message = " > Loading BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
 
   
    for (const auto & entry : fs::directory_iterator(path_map))
    {
        string dir_path = entry.path();
		debug_message(dir_path);
        string sample = base_name(dir_path);

        string bamadjrealign = dir_path + "/" + sample + ".adjusted.indel_realign.bam";
        string bamadjnoduprealign = dir_path + "/" + sample + ".adjusted.nodup.indel_realign.bam";

        string bamadj = dir_path + "/" + sample + ".adjusted.bam";
        string bamadjnodup = dir_path + "/" + sample + ".adjusted.nodup.bam";
 
        string bamunique = dir_path + "/" + sample + ".unique.bam";
        string bamuniquenodup = dir_path + "/" + sample + ".unique.nodup.bam";
 
 
		int bam_to_include_help = 0;
		string bam_to_include = "";
		if ((bam_to_include_help == 0) && (fileExists(bamadjnoduprealign))) {bam_to_include_help = 1; bam_to_include = bamadjnoduprealign;}
		if ((bam_to_include_help == 0) && (fileExists(bamadjrealign))) {bam_to_include_help = 1; bam_to_include = bamadjrealign;}
		if ((bam_to_include_help == 0) && (fileExists(bamadjnodup))) {bam_to_include_help = 1; bam_to_include = bamadjnodup;}
		if ((bam_to_include_help == 0) && (fileExists(bamadj))) {bam_to_include_help = 1; bam_to_include = bamadj;}
		if (bam_to_include == "") {continue;}
		
		string modeco = "whole-genome or amplicon data";
		if (v_nanopore == 1) {modeco = "Nanopore data";}
		if (v_exome == 1) {modeco = "Exome data";}


        if (fileExists(bam_to_include))
        {
            string cmd = v_samtools + " view -H " + bam_to_include;
            string head = GetStdoutFromCommand(cmd.c_str());
            int validbam = 0;
            if ((head.find("hla-mapper") != std::string::npos) && (head.find(modeco) != std::string::npos)) {validbam = 1;}
            if (validbam != 1) {continue;}
            
            cmd = v_samtools + " samples " + bam_to_include;
            head = GetStdoutFromCommand(cmd.c_str());
            vector <string> fields;
            string sample_id = "";
            if (head.size() != 0)
            {
                boost::split(fields,head,boost::is_any_of("\t"));
                sample_id = fields[0];
            }
            if (sample_id == "") {continue;}
			
				filepaths[sample_id] = bam_to_include;
			
            if (failed_samples.find(sample_id) == failed_samples.end()) {filedb.push_back(bam_to_include);}
            continue;
        }
    }
    
	if (filedb.size() == 0)
    {
        v_message = "The list of BAM files is empty!";
        warnings.push_back (v_message);
        return;
    }

	if (v_clair == 1) {
		if (! fileExists(v_clair_model) ) {
			v_message = "Please indicate the Clair3 model!";
        	warnings.push_back (v_message);
        	return;
		}
	}

	
    v_message = " > Processing " + to_string(filedb.size()) + " BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    debug_message("Loading bams - done");

    
	for (auto item : filepaths)
	{
		string sample = item.first;
		string file = item.second;
		ensure_bam_is_indexed(file, " > Indexing BAM for " + sample);
	}




    
    debug_message("Loading regions and targets - start");

	// Loading regions list
	
    v_message = " > Loading targets";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    
    map <pair<string, string>,int> regions;
    map <string,int> valid_genes;


    string typegen = "";
	string path_bed = "";
    
	if (v_cds == 1) {typegen = ".CDS."; path_bed = v_db + "/genotype/bed";}
    if (v_full == 1) {typegen = ".full."; path_bed = v_db + "/genotype/bed";}
    if (v_exons == 1) {typegen = ".exons."; path_bed = v_db + "/genotype/bed";}
    if (v_customize == 1) {typegen = ".bed"; path_bed = v_output + "/customize/";}
 	
 


  
	if (v_regions != "") {path_bed = v_regions;}
 
	for (const auto & entry : fs::directory_iterator(path_bed))
    {
        if (base_name(entry.path()).substr(0,1) == ".") {continue;}

		debug_message(entry.path());
        if (base_name(entry.path()).find(typegen) != std::string::npos)
        {
            string gene = base_name(entry.path());
            boost::replace_all(gene, ".CDS.bed", "");
            boost::replace_all(gene, ".full.bed", "");
            boost::replace_all(gene, ".exons.bed", "");
            boost::replace_all(gene, ".bed", "");
            boost::replace_all(gene, ".ncopy", "");


            ifstream bedfile (entry.path().c_str());
            for( std::string line; getline(bedfile, line ); )
            {
                if (line == "") {continue;}
                vector <string> data;
                boost::split(data,line,boost::is_any_of("\t"));
                if (data.size() == 0) {continue;}
                pair <string,string> k;
                k = make_pair(gene,data[0] + ":" + data[1] + "-" + data[2]);
                valid_genes[gene] = 1;
                regions[k] = 1;
            }
            bedfile.close();
        }
    }
    debug_message("Loading targets - end");
   
    if (valid_genes.size() == 0)
	{
		v_message = " > there is no target to process. Quitting...";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		return;
	}


 
	debug_message("Checking copy numbers or setting to 2");
    for (auto item : filepaths)
	{
		string sample = item.first;
		for (auto genes : valid_genes)
		{
			string gene = genes.first;
			pair k = make_pair(sample,gene);
			if (copynumber.find(k) == copynumber.end()) {copynumber[k] = "2";}
			if (copynumber[k] == "NA") {copynumber[k] = "2";}
		}
	}
    debug_message("Checking copy numbers  - end");


	
	debug_message("Loading homopolymeric regions");
	//HOMOPOLYMER REGIONS
	string homopol_file = v_resources + "/homopolymers.txt";
	if (! fileExists(homopol_file)) {warnings.push_back("There is something wrong with this database!"); return;}
	map <int,int> homopol_sites;
	ifstream homopol_ifs(homopol_file.c_str());
	for( std::string line; getline( homopol_ifs, line ); )
	{
		if (line == "") {continue;}
		vector <string> data;
		boost::split(data,line,boost::is_any_of("\t"));
		for (int a = stoi(data[1]); a <= stoi(data[2]); a++)
		{
			homopol_sites[a] = 1;
		}
	}
	homopol_ifs.close();
	debug_message("Loading homopolymeric regions - end");
	
	 


	//threads per sample
	int threads_per_sample = stoi(v_threads) / filedb.size();
	if (threads_per_sample < 1) {threads_per_sample = 1;}



	for (auto &item : valid_genes)
	{
        string gene = item.first;
        if (gene == "") {continue;}
		
		if (v_target != "")
        {
            if (targets.find(gene) == targets.end()) {continue;}
        }
		
		v_message = " > Processing " + gene + " ...";
		screen_message (screen_size, 0, v_message, 0, v_quiet);
		

		// loading ignored positions
		map <int,int> ignored_positions;
		string bed = v_resources + "/bed/" + gene + ".ignore.bed";
		
		ifstream ig (bed.c_str());
		for( std::string line; getline( ig, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			int start = stoi(data[1]);
			int end = stoi(data[2]);
			for (int a = start; a <= end; a++)
			{
				ignored_positions[a] = 1;
			}
		}
		ig.close();
		
		
		if (v_exome == 1) {
			// loading ignored positions
			string bed = v_resources + "/bed/" + gene + ".ignore.exome.bed";
		
			ifstream ig (bed.c_str());
			for( std::string line; getline( ig, line ); )
			{
				if (line == "") {continue;}
				vector <string> data;
				boost::split(data,line,boost::is_any_of("\t"));
				int start = stoi(data[1]);
				int end = stoi(data[2]);
				for (int a = start; a <= end; a++)
				{
					ignored_positions[a] = 1;
				}
			}
			ig.close();		
		}
		
		
		// Loading exon positions
    	map <int,int> exon_positions;
		bed = v_resources + "/bed/" + gene + ".CDS.bed";
		if (v_regions != "") {bed = v_regions + gene + ".CDS.bed";}
		
		ifstream exon (bed.c_str());
		for( std::string line; getline( exon, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			int start = stoi(data[1]);
			int end = stoi(data[2]);
			for (int a = (start - 1); a <= (end + 1); a++)
			{
				exon_positions[a] = 1;
			}
		}
		exon.close();

		

		


		

		map <pair<string,string>,int> motifs_per_alleles;
		map <string,int> number_of_motifs_per_alleles;
		string motif_file = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".motifs_cds.txt";
		if (v_full == 1) {motif_file = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".motifs_full.txt";}
		if (v_customize == 1) {motif_file = v_output + "/customize/" + gene + ".customized_motifs.txt";}
		ifstream motif(motif_file.c_str());
		for( std::string line; getline( motif, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			vector <string> list;
			boost::split(list,data[1],boost::is_any_of(","));
			number_of_motifs_per_alleles[data[0]] = list.size();
			for (auto item : list) {
				pair <string,string> key = make_pair(data[0],item);
				motifs_per_alleles[key] = 1;
			}
		}
		motif.close();
			



		
		//FASTA REFERENCE
		string ref_fas = "";
		if (v_full == 1) {ref_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.fas";}
		if (v_cds == 1) {ref_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".cds.plot.fas";}
		if (v_exons == 1) {ref_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.fas";}
		if (v_customize == 1) {ref_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.fas";}
 
 
 
		//VALID POSITIONS
 		map <int,int> valid_positions;
		for (auto values : regions)
		{
			string subgene = values.first.first;
			if (subgene == gene)
			{
				string region = values.first.second;
				vector <string> data;
				boost::split(data,region,boost::is_any_of(":"));
				string positions = data[1];
				boost::split(data,positions,boost::is_any_of("-"));
				int start = stoi(data[0]);
				int end = stoi(data[1]);
				if ((v_cds == 1) || (v_exons == 1))
				{
					for (int a = (start - 2); a <= (end + 2); a++) {valid_positions[a]=1;}				
				}
				else {
					for (int a = start; a <= end; a++) {valid_positions[a]=1;}
				}
		
			}
		}
 


 
 
		//REFSIZES
		map <string,float> refsizes;
		map <string,string> refseqs;
		string refsize = "";
		ifstream file(ref_fas.c_str());
		string id = "";
		for( std::string line; getline( file, line ); )
		{
			if (line == "") {continue;}
			if (line.substr(0,1) == ">") {id = line.substr(1); continue;}
			string seq = line;
			refseqs[id] = seq;
			boost::replace_all(seq, "N", "");
			float size = float(seq.length());
			refsizes[id] = size;
		}
		file.close();
 

		string subgene = gene;
		if ((gene == "HLA-DMA") || (gene == "HLA-DMB")) {subgene = "HLA-DM";}
		if ((gene == "TAP1") || (gene == "TAP2")) {subgene = "TAP";}
		if ((gene == "HLA-DPA1") || (gene == "HLA-DPB1")) {subgene = "HLA-DPAB1";}


		// Loading always included
		vector <string> alleles_to_include_gene;
		string alwaysonfile = v_db + "/genotype/always_included.txt";
		ifstream alwayson(alwaysonfile.c_str());
		for( std::string line; getline( alwayson, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			if (data[0] == gene) {
				alleles_to_include_gene.push_back(data[1]);
			}
		}
		alwayson.close();
		
		
		

		// Loading always exclude
		vector <string> alleles_to_exclude_gene;
		string alwaysofffile = v_db + "/genotype/always_excluded.txt";
		ifstream alwaysoff(alwaysofffile.c_str());
		for( std::string line; getline( alwaysoff, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			if (data[0] == gene) {
				alleles_to_exclude_gene.push_back(data[1]);
			}
		}
		alwaysoff.close();
		

		
		// SAMPLE LOOP

		int maxrunningthreads = stoi(v_threads);
		int maxinternalthreads = 1;
		if (v_clair == 1) {
			maxrunningthreads = 2;
			maxinternalthreads = int(stoi(v_threads) / 2);
		}

		ThreadPool pool_sample(maxrunningthreads);
		std::vector< std::future<int> > results_sample;
		float samplesize = float(filepaths.size());
		
		
		
		string cmd = "mkdir " + v_output_adjusted + gene;
		GetStdoutFromCommand(cmd.c_str());
		


		string bed_file = v_resources + "/bed/" + gene + ".CDS.bed";
		string bed_full = v_resources + "/bed/" + gene + ".full.bed";
		if (v_full == 1) {bed_file = v_resources + "/bed/" + gene + ".full.bed";}
		if (v_customize == 1) {bed_file = v_output + "/customize/" + gene + ".bed";}
		


		string outbedfile = v_output_adjusted + gene + "/" + gene + ".bed";
		ofstream outbed;
		outbed.open (outbedfile.c_str());
		ifstream bedinp(bed_file.c_str());
		for( std::string line; getline( bedinp, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			
			
			int start = stoi(data[1]);
			start = start - 5;
			int end = stoi(data[2]);
			if (stoi(data[2]) != 33009536) {
				end = end + 5;
			}
			outbed << data[0] << "\t" << to_string(start) << "\t" << to_string(end) << endl;
		}
		bedinp.close();
		outbed.close();
		bed_file = outbedfile;





		map <string,string> list_off_identical_calls;
		if (v_customize == 1)
		{
			string list_file = v_output + "/customize/" + gene + ".identical_sequences.txt";
			ifstream list_read(list_file.c_str());
			for( std::string line; getline( list_read, line ); )
			{
				if (line == "") {continue;}
				vector <string> data;
				boost::split(data,line,boost::is_any_of(";"));
				list_off_identical_calls[data[0]] = data[0];
				for (int a = 1; a < data.size(); a++)
				{
					list_off_identical_calls[data[0]].append(" = " + data[a]);
				}
			}
			list_read.close();
		}
		




		string v_ref_gene_bam = v_resources + "/known_sequences/" + gene + "/" + gene + ".bam";

		float sample_progress_count = 0;
		float sample_count = filepaths.size();


	
		
		for (auto item : filepaths)
		{
			string sample = item.first;
			string bam = item.second;

			results_sample.emplace_back(
				pool_sample.enqueue([maxinternalthreads, bed_full, sample,bam,&list_off_identical_calls,&refseqs,gene,&alleles_to_include_gene,&alleles_to_exclude_gene,sample_count,&sample_progress_count,&copynumber,&valid_positions,&ignored_positions,v_ref_gene_bam,subgene,v_output_adjusted,&refsizes,threads_per_sample,&ref_fas,bed_file,&motifs_per_alleles,&number_of_motifs_per_alleles,homopol_sites]
					{
						

						// Output struct for sample
						mtx_genotype.lock();
						string cmd = "mkdir " + v_output_adjusted + gene + "/samples/";
						GetStdoutFromCommand(cmd.c_str());
						cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample;
						GetStdoutFromCommand(cmd.c_str());
						cmd = "mkdir " + v_output_adjusted + gene + "/reports/";
						GetStdoutFromCommand(cmd.c_str());
						mtx_genotype.unlock();
	
						
					
						string current_bam = bam;
						int internal_clair = v_clair;


						pair <string,string> keycp = make_pair(sample,gene);
						string current_copy_number = "2";
						auto it = copynumber.find(keycp);
						if (it != copynumber.end()) {
							current_copy_number = it->second;
						}
//						string current_copy_number = copynumber[keycp];
						string cn = current_copy_number;
						string nullallele = gene + "*null";
						string unresolved = gene + "*unresolved";

						
						if (current_copy_number == "0")
						{
							string chr = chr_hg38[subgene];							
							ofstream report;
							string outrep = v_output_adjusted + gene + "/reports/" + sample + "." + gene + ".txt";
							string outrepcopy = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".txt";
							report.open (outrep.c_str());
							report << "Sample\tCopy_number\tChr\tAllele_A\tAllele_B\tAllele_C\tAllele_D\tTested_genotypes\tValid_genotypes\tMismatches\tMissed_genotypes\tMissed_list\tRatio\tNotes" << endl;
							string res = sample + "\t" + cn + "\t" + chr + "\t" + nullallele + "\t" + nullallele + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
							report << res;
							report.close();
							
							mtx_genotype.lock();
							cmd = "cp " + outrep + " " + outrepcopy;
							GetStdoutFromCommand(cmd);
							mtx_genotype.unlock();
							
							return 1;
						}						
						
						if (current_copy_number == "4")
						{
							string chr = chr_hg38[subgene];							
							ofstream report;
							string outrep = v_output_adjusted + gene + "/reports/" + sample + "." + gene + ".txt";
							string outrepcopy = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".txt";
							report.open (outrep.c_str());
							report << "Sample\tCopy_number\tChr\tAllele_A\tAllele_B\tAllele_C\tAllele_D\tTested_genotypes\tValid_genotypes\tMismatches\tMissed_genotypes\tMissed_list\tRatio\tNotes" << endl;
							string res = sample + "\t" + cn + "\t" + chr + "\t" + "NA" + "\t" + "NA" + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
							report << res;
							report.close();
							
							mtx_genotype.lock();
							cmd = "cp " + outrep + " " + outrepcopy;
							GetStdoutFromCommand(cmd);
							mtx_genotype.unlock();
							
							return 1;
						}							
						
/*	
					if (cn == "4") {
						string res = sample + "\t" + cn + "\t" + chr + "\t" + unresolved + "\t" + unresolved + "\t" + unresolved + "\t" + unresolved + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
						results_ratio[1] = res;
						results_dif[0] = res;
					}						
*/
						
						if (v_secondary == 1)
						{
							string region = chr_hg38[subgene] + ":" + to_string(gene_opt_start[subgene]) + "-" + to_string(gene_opt_end[subgene]);
							string cmd = v_samtools + " view -h " + current_bam + " " + region;
							string out = GetStdoutFromCommand(cmd.c_str());
							vector <string> lines;
							boost::split(lines,out,boost::is_any_of("\n"));
							string samout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".secondary_included.sam";
							string bamout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".secondary_included.bam";
							ofstream outfile;
							outfile.open (samout.c_str());
							
							for (auto line : lines)
							{
								if (line == "") {continue;}
								if (line.substr(0,1) == "[") {continue;}
								if (line.substr(0,1) == "@") {outfile << line << endl; continue;}
								vector <string> data;
								boost::split(data,line,boost::is_any_of("\t"));
								if (data[1] == "*") {continue;}
								int flag = stoi(data[1]);
								if (flag > 2000) {continue;}
								if (flag > 200) {
									flag = flag - 256;
									data[1] = to_string(flag);
									string newline = data[0];
									for (int a = 1; a < data.size(); a++) {newline.append("\t" + data[a]);}
									outfile << newline << endl; continue;
									continue;
								}
								outfile << line << endl; continue;
							}
							outfile.close();
							
							cmd = v_samtools + " view -hb -o " + bamout + " " + samout;
							out = GetStdoutFromCommand(cmd.c_str());
							cmd = v_samtools + " index " + bamout;
							out = GetStdoutFromCommand(cmd.c_str());
							current_bam = bamout;
						}
						


						// Reducing coverage
						float depth_count = 0;
						float depth_sum = 0;
						ifstream bedinp(bed_file.c_str());
						for( std::string line; getline( bedinp, line ); )
						{
							if (line == "") {continue;}
							vector <string> data;
							boost::split(data,line,boost::is_any_of("\t"));
							string region = data[0] + ":" + data[1] + "-" + data[2];
							string depthcmd = v_samtools + " coverage -r " + region + " " + current_bam;
							string out = GetStdoutFromCommand(depthcmd.c_str());

							vector <string> lines;
							boost::split(lines,out,boost::is_any_of("\n"));
							for (auto item : lines)
							{
								if (item == "") {continue;}
								if (item.substr(0,1) == "#") {continue;}
								if (item.substr(0,1) == "[") {continue;}
								vector <string> fields;
								boost::split(fields,item,boost::is_any_of("\t"));
								if (fields.size() >= 7) {

									try {
									size_t pos = 0;
        							float parsed = std::stof(fields[6], &pos);
									if (pos == fields[6].length()) {
            							depth_sum = depth_sum + parsed;
										depth_count++;
  									} 

									} catch (const std::exception&) {}
								}
							}
						}
						bedinp.close();
						float depthvalue = 0;
						if (depth_count > 0) {
						 	depthvalue = depth_sum / depth_count;
						}


						if (depthvalue < 8) {
							string message = "    - Low read depth for " + sample + " and " + gene;
    						mtx_genotype.lock();
							screen_message (screen_size, 0, message, 1, v_quiet);
							sample_progress_count++;
							mtx_genotype.unlock();
							return 1;
						}
						
						if ((depthvalue > downsampling) && (v_exome == 0))
						{
							float reduce = downsampling / depthvalue;
							string bamout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".bam";
							string cmd = v_samtools + " view -hb --region-file " + bed_file + " -s " + to_string(reduce) + " -o " + bamout + " " + current_bam;
							string out = GetStdoutFromCommand(cmd.c_str());
							cmd = v_samtools + " index " + bamout;
							out = GetStdoutFromCommand(cmd.c_str());
							
							current_bam = bamout;
							depthvalue = downsampling;
						}
						
						float minmotifdepth = (depthvalue * 0.1);
						if (minmotifdepth < 2) {minmotifdepth  = 2;}
						if (v_exome == 1) {minmotifdepth  = 2;}



						cmd = v_samtools + " depth -b " + bed_file + " " + current_bam;
						string depth_lines = GetStdoutFromCommand(cmd);
						vector <string> lines;
						map <int,int> depth_values;
						boost::split(lines,depth_lines,boost::is_any_of("\n"));
						for (auto line : lines)
						{
							if (line == "") {continue;}
							if (line.substr(0,1) == "[") {continue;}
							vector <string> fields;
							boost::split(fields,line,boost::is_any_of("\t"));
							if (fields.size() >= 3) {
								try {
									size_t pos = 0;
									int result = std::stoi(fields[2], &pos);
									if (pos == fields[2].length()) {
            							depth_values[stoi(fields[1])] = result;
        							}
									} 									
									catch (const std::exception&) {
										//depth_values = 0;
									}
							}
						}

						int threshold_depth = get_percentile_threshold(depth_values, 95.0);

						

						map <int,int> threshold_depth_exome;
						if (v_exome == 1) { threshold_depth_exome = exome_thresholds (depth_values);}


						// Get candidate alleles
						string r1 = v_output + "/map/" + sample + "/" + sample + "_" + subgene + "_R1.fastq.gz";
						string r2 = v_output + "/map/" + sample + "/" + sample + "_" + subgene + "_R2.fastq.gz";
						string r0 = v_output + "/map/" + sample + "/" + sample + "_" + subgene + "_R0.fastq.gz";

						vector <string> valid_fastq;
						if (fileExists(r0))	{valid_fastq.push_back(r0);}
						if (fileExists(r1))	{valid_fastq.push_back(r1);}	
						if (fileExists(r2))	{valid_fastq.push_back(r2);}
						
						
						unordered_map <string,int> motif_count;
						for (auto file : valid_fastq)
						{
							debug_message("Processing " + file);
							std::ifstream fileread(file, std::ios_base::in | std::ios_base::binary);
							try {
								boost::iostreams::filtering_istream in1;
								in1.push(boost::iostreams::gzip_decompressor());
								in1.push(fileread);
							
								for(std::string str; std::getline(in1, str); )
								{
									string idr1 = str;
									getline( in1, str );
									string seqr1 = str;
									getline( in1, str );
									string infor1 = str;
									getline( in1, str );
									string qualr1 = str;
									
									for (int a = 0; a < (seqr1.size() - motif_select_size);a++)
									{
										string sub = seqr1.substr(a,motif_select_size);
										motif_count[sub]++;
										string rev = reverse_and_complement(sub);
										motif_count[rev]++;
									}
								}
								fileread.close();
							}
						    catch(const boost::iostreams::gzip_error& e) {
								std::cout << e.what() << '\n';
							}
						}

						
						map <string,int> count_motif_by_ref;
						map <string,int> valid_refs_by_motif;
						
						for (auto motifdata : motifs_per_alleles)
						{
							string allele = motifdata.first.first;
							string motif = motifdata.first.second;
							int n = motif_count[motif];
							if (n >= minmotifdepth) {
								count_motif_by_ref[allele]++;
							}
		
						}
						
						
						map <string,int> allele_groups_to_include;
						for (auto motifdata : count_motif_by_ref)
						{
							string allele = motifdata.first;
							int n = motifdata.second;
							int check = number_of_motifs_per_alleles[allele] - 1;

							if (n >= check) {

								bool found = std::find(alleles_to_exclude_gene.begin(), alleles_to_exclude_gene.end(), allele) != alleles_to_exclude_gene.end();
								if (found) {continue;}								
								
								valid_refs_by_motif[allele] = 1;
								
								vector <string> fields;
								boost::split(fields,allele,boost::is_any_of(":"));
								string group = fields[0];
								if (fields.size() >= 2) {group.append(":" + fields[1]);}
								allele_groups_to_include[group] = 1;
							}
						}
						motif_count.clear();
						

						for (auto test : alleles_to_include_gene)
						{
								valid_refs_by_motif[test] = 1;
						}




						map <string,int> used;
						map <string,int> alleles_to_include;
						ofstream list_of_alleles;
						string outlist = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".candidate_allele_list.txt";
						list_of_alleles.open (outlist.c_str());
						for (auto item : valid_refs_by_motif)
						{
							string allele = item.first;
							vector <string> fields;
							boost::split(fields,allele,boost::is_any_of(":"));
							string suballele = fields[0];

							if (fields.size() >= 2)
							{
								suballele.append(":" + fields[1]);
							}

							if ((gene != "MICA") && (gene != "MICB"))
							{
								if (fields.size() > 2)
								{
									suballele.append(":" + fields[2]);
								}
							}
							
							if ((allele.substr((allele.length()-1),1) == "N") &&  (suballele.substr((suballele.length()-1),1) != "N")) {suballele.append("N");}
							if ((allele.substr((allele.length()-1),1) == "S") &&  (suballele.substr((suballele.length()-1),1) != "S")) {suballele.append("S");}
							if ((allele.substr((allele.length()-1),1) == "L") &&  (suballele.substr((suballele.length()-1),1) != "L")) {suballele.append("L");}
							if ((allele.substr((allele.length()-1),1) == "Q") &&  (suballele.substr((suballele.length()-1),1) != "Q")) {suballele.append("Q");}

							if (v_cds == 1) {
								if (used.find(suballele) != used.end()) {continue;}
							}
							used[suballele] = 1;
							list_of_alleles << allele << endl;
							alleles_to_include[allele] = 1;
						}
						list_of_alleles.close();		
						count_motif_by_ref.clear();

						if (alleles_to_include.size() == 0)
						{
							mtx_genotype.lock();
							sample_progress_count++;
							mtx_genotype.unlock();
							return 1;
						}

						
						
						ofstream CP;
						string outcp = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".copynumbers.txt";
						CP.open (outcp.c_str());
						for (auto item : alleles_to_include)
						{
							CP << item.first << "\t1" << endl;
						}
						pair <string,string> key = make_pair(sample,gene);
						CP << sample << "\t" <<  current_copy_number << endl;
						CP.close();

						

						string vcfout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".raw.vcf";
						string vcflog = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".raw.vcf.log";

						
						
						if (internal_clair == 1) {
							
							cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample + "/clair3";
							GetStdoutFromCommand(cmd.c_str());
							cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample + "/clair3/references";
							GetStdoutFromCommand(cmd.c_str());
							cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample + "/clair3/gvcf";
							GetStdoutFromCommand(cmd.c_str());
							cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample;
							GetStdoutFromCommand(cmd.c_str());

							vector <string> gvcfs;

							for (auto selected : alleles_to_include)
							{
								string allele_original_name = selected.first;
								string allele_transformed = selected.first;
								boost::replace_all(allele_transformed, "*", "_");
								boost::replace_all(allele_transformed, ":", "_");

								
								string bamoutallele = v_output_adjusted + gene + "/samples/" + sample + "/clair3/references/" + allele_original_name + ".bam";
								cmd = v_samtools + " view -hb " + " -r " + allele_original_name+ " -o " + bamoutallele + " --write-index " + v_ref_gene_bam;
								GetStdoutFromCommand(cmd.c_str());

								cmd = "run_clair3.sh --enable_phasing --snp_min_af=0.01 --indel_min_af=0.01 --min_coverage=1 --bam_fn='" + bamoutallele + "' --ref_fn='" + v_ref + "' --threads=" + to_string(maxinternalthreads) +" --platform=ont --model_path='" + v_clair_model + "' --sample_name=" + allele_transformed + " --gvcf --output='" + v_output_adjusted + gene + "/samples/" + sample + "/clair3/gvcf/" + allele_transformed + "' --bed_fn='" + bed_file + "'";
								GetStdoutFromCommand(cmd.c_str());

								string expected_out_gvcf = v_output_adjusted + gene + "/samples/" + sample + "/clair3/gvcf/" + allele_transformed + "/merge_output.gvcf.gz";

								if (! fileExists(expected_out_gvcf)){
									cmd = "run_clair3.sh --enable_phasing --snp_min_af=0.01 --indel_min_af=0.01 --min_coverage=1 --bam_fn='" + bamoutallele + "' --ref_fn='" + v_ref + "' --threads=" + to_string(maxinternalthreads) +" --platform=ont --model_path='" + v_clair_model + "' --sample_name=" + allele_transformed + " --gvcf --output='" + v_output_adjusted + gene + "/samples/" + sample + "/clair3/gvcf/" + allele_transformed + "' --bed_fn='" + bed_full + "'";
									GetStdoutFromCommand(cmd.c_str());
								}

								if (! fileExists(expected_out_gvcf)){
									mtx_genotype.lock();
									string message = "    - Clair3 failed for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									message = "    - Switching to Freebayes for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									mtx_genotype.unlock();
									internal_clair = 0;
									break;
								}

								string renamedgvcf = v_output_adjusted + gene + "/samples/" + sample + "/clair3/gvcf/" + allele_transformed + "/" + allele_transformed + ".merge_output.gvcf.gz";
								cmd = "mv " + expected_out_gvcf + " " + renamedgvcf;
								GetStdoutFromCommand(cmd.c_str());

								cmd = "tabix -p vcf " + renamedgvcf;
								GetStdoutFromCommand(cmd.c_str());

								if (fileExists(renamedgvcf)){
									gvcfs.push_back(renamedgvcf);
								}


							}


							if (internal_clair == 1) {
								cmd = "run_clair3.sh --enable_phasing --bam_fn='" + current_bam + "' --ref_fn='" + v_ref + "' --threads=" + to_string(maxinternalthreads) + " --platform=ont --model_path='" + v_clair_model + "' --sample_name=" + sample  + " --gvcf --output='" + v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + "' --bed_fn='" + bed_file + "'";
								GetStdoutFromCommand(cmd.c_str());
								string expected_out_gvcf = v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + "/merge_output.gvcf.gz";
								
								if (! fileExists(expected_out_gvcf))
								{
									cmd = "run_clair3.sh --enable_phasing --bam_fn='" + current_bam + "' --ref_fn='" + v_ref + "' --threads=" + to_string(maxinternalthreads) + " --platform=ont --model_path='" + v_clair_model + "' --sample_name=" + sample  + " --gvcf --output='" + v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + "' --bed_fn='" + bed_full + "'";
									GetStdoutFromCommand(cmd.c_str());
								}
								
								if (! fileExists(expected_out_gvcf)){
									mtx_genotype.lock();
									string message = "    - Clair3 failed for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									message = "    - Switching to Freebayes for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									mtx_genotype.unlock();
									internal_clair = 0;
								}

								if (fileExists(expected_out_gvcf)){
									gvcfs.push_back(v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + "/" + "merge_output.gvcf.gz");
								}

							}


							if (internal_clair == 1) {

								std::random_device rd;
								std::mt19937 gen(rd());
								std::uniform_int_distribution<> dist(1, 1000);
								int randomNumber = dist(gen);


								string clairconfig = v_db + "/genotype/clair3/clair3.yml"; 
								string outdir = v_output_adjusted + gene + "/samples/" + sample + "/clair3/joining_gvcfs_" + to_string(randomNumber );
								string joinlog = v_output_adjusted + gene + "/samples/" + sample + "/clair3/join.log";
								string outvcf = v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + ".vcf";
								string outvcfraw = v_output_adjusted + gene + "/samples/" + sample + "/clair3/" + sample + ".converted.vcf";
								cmd = "glnexus_cli --threads " + to_string(maxinternalthreads) + " --config " + clairconfig + " --dir '" + outdir + "'";
								for (auto gvcf: gvcfs)
								{
									cmd.append(" " + gvcf);
								}
								cmd.append (" 2> " + joinlog + " | bcftools view -o " + outvcf + " >>" + joinlog);
								GetStdoutFromCommand(cmd.c_str());

								filterAndRewriteVcf(outvcf, outvcfraw, outcp);
								if (! fileExists(outvcfraw)) {
									mtx_genotype.lock();
									string message = "    - Clair3 failed for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									message = "    - Switching to Freebayes for " + sample + " and " + gene;
									screen_message (screen_size, 0, message, 1, v_quiet);
									mtx_genotype.unlock();
									internal_clair = 0;								
								}

								cmd = "cp " + outvcfraw + " " + vcfout;
								GetStdoutFromCommand(cmd.c_str());
							}

						}
						
						
						
						if (internal_clair == 0) {

							string bamoutref = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".reference.bam";
							cmd = v_samtools + " view -hb " + " -R " + outlist + " -o " + bamoutref + " --write-index " + v_ref_gene_bam;
							GetStdoutFromCommand(cmd.c_str());

							cmd = v_freebayes + " -m 20 -q 20 -C 2 -E 2 -b " + bamoutref + " -b " + current_bam + " -A " + outcp + " -f " + v_ref + " -t " + bed_file + " -v " + vcfout + " > " + vcflog;

							if (gene == "HLA-DRB5")
							{
								cmd = v_freebayes + " --haplotype-length 70 -m 20 -q 20 -C 2 -E 2 -b " + bamoutref + " -b " + current_bam + " -A " + outcp + " -f " + v_ref + " -t " + bed_file + " -v " + vcfout + " > " + vcflog;
							}
						

							if (v_nanopore == 1)
							{
								cmd = v_freebayes + " -m 20 -q 10 -C 4 -E 2 -b " + bamoutref + " -b " + current_bam + " -A " + outcp + " -f " + v_ref + " -t " + bed_file + " -v " + vcfout + " > " + vcflog;
							}
							GetStdoutFromCommand(cmd.c_str());



							int failed = 0;
							if (filesize(vcfout.c_str()) == 0) {failed = 1;}
							if (filesize(vcflog.c_str()) != 0) {failed = 2;}
							if (failed == 1) {
								mtx_genotype.lock();
								sample_progress_count++;
								mtx_genotype.unlock();
								return 1;
							}
							if (failed == 2) {
								mtx_genotype.lock();
								sample_progress_count++;
								mtx_genotype.unlock();
								return 1;
							}

						}

						string vcfouttrim = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".trimmed.vcf";
						cmd = v_bcftools + " view --trim-alt-alleles -o " + vcfouttrim + " " + vcfout;
						GetStdoutFromCommand(cmd.c_str());
						
						
						map <string,int> must_keep;
						vector <string> samples_list;

						ifstream vcftmp (vcfouttrim.c_str());
						for( std::string line; getline(vcftmp, line ); )
						{
							if (line == "") {continue;}
							if (line.substr(0,2) == "##")
							{
								continue;
							}
							if (line.substr(0,2) == "#C")
							{
								boost::split(samples_list,line,boost::is_any_of("\t"));
								continue;
							}
							vector <string> data;
							boost::split(data,line,boost::is_any_of("\t"));

							for (int a = 8; a < data.size(); a++){
								if (samples_list[a].find("ref_") == std::string::npos){continue;}
								vector <string> fields;
								boost::split(fields,data[a],boost::is_any_of(":"));
								if (fields[0] == ".") {continue;}
								if (fields[0] == "1"){must_keep[data[1]] = 1;}
								if (fields[0] == "2"){must_keep[data[1]] = 1;}
								if (fields[0] == "3"){must_keep[data[1]] = 1;}
								if (fields[0] == "4"){must_keep[data[1]] = 1;}
								if (fields[0] == "5"){must_keep[data[1]] = 1;}
								if (fields[0] == "6"){must_keep[data[1]] = 1;}
							}
						}
						vcftmp.close();
				
			  
			
			
						vector <string> samples;
						map <int,string> snp_data;
						map <pair<int,string>,string> vcf_data;
						string sampleline = "";
						string headdata;
						
						headdata.append("##fileformat=VCFv4.2\n");
						headdata.append("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
						headdata.append("##reference=hg38\n");
						headdata.append("##contig=<ID=chr6,length=170805979>\n");
						headdata.append("##contig=<ID=chr6_GL000251v2_alt,length=4795265>\n");
						headdata.append("##contig=<ID=chr6_GL000254v2_alt,length=4827813>\n");

						headdata.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
						headdata.append("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n");
						headdata.append("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Number of observation for each allele\">\n");
						headdata.append("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"ID of Phase Set for Variant\">\n");
						

					
						string vcfouttrimtreated = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".treated.vcf";
						ifstream vcf (vcfouttrim.c_str());
						ofstream TREATEDVCF;
						TREATEDVCF.open (vcfouttrimtreated.c_str());
						
						TREATEDVCF << headdata;

						string vcfouttrimtreatedlog = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".treated.vcf.log";
						ofstream LOG;
						LOG.open (vcfouttrimtreatedlog.c_str());

						vector <string> sample_list_in_vcf;
						for( std::string line; getline(vcf, line ); )
						{
							if (line == "") {continue;}
							if (line.substr(0,2) == "##") 
							{
								continue;
							}
							
							if (line.substr(0,2) == "#C") 
							{
								boost::split(sample_list_in_vcf,line,boost::is_any_of("\t"));
								boost::split(samples,line,boost::is_any_of("\t"));
								TREATEDVCF << line << endl;
								sampleline = line;
								continue;
							}
							
							
							vector <string> data;
							boost::split(data,line,boost::is_any_of("\t"));

							if (must_keep.find(data[1]) == must_keep.end()) {
								if (data[4] == ".") {continue;}
								if (data[4] == "*") {continue;}
								if (data[5] == "0") {continue;}
							}
							
							int pos = stoi(data[1]);
							data[8] = "GT:DP:AD:PS";
							data[7] = ".";
							data[6] = ".";
							data[5] = ".";
							
							int start = stoi(data[1]);
							int size = data[3].size() - 1;
							vector <string> alts;
							boost::split(alts,data[4],boost::is_any_of(","));
							if (alts.size() == 0) 
							{ 
								if ((data[4].size() - 1) > size) { int size = data[4].size() - 1;}
							}
							if (alts.size() > 0) 
							{ 
								for (auto alt: alts)
								{
								if ((alt.size() - 1) > size) { int size = alt.size() - 1;}
								}								
							}							
														
							int valid_pos_check = 0;
							for (int check = start; check <= (start + size); check++)
							{
								if (valid_positions.find(check) != valid_positions.end()) {valid_pos_check = 1;}
							}
							if (valid_pos_check == 0) {continue;}							
							
							if (ignored_positions.find(pos) != ignored_positions.end()) {continue;}
					
							snp_data[pos] = data[0] + "\t" + data[1] + "\t" + data[2] + "\t" + data[3] + "\t" + data[4] + "\t" + data[5] + "\t" + data[6] + "\t" + data[7] + "\t" + "GT:DP:AD:PS";
							
							string newline = data[0];
							for (int a = 1; a <= 8; a++) {newline.append("\t" + data[a]);} 
							for (int a = 9; a < data.size(); a++)
							{
								string samplename = sample_list_in_vcf[a];
								
								vector <string> fields;
								boost::split(fields,data[a],boost::is_any_of(":"));
								string value = fields[0] + ":" + fields[1] + ":" + fields[2] + ":.";
								
								if (fields[0] == ".") {value = ".:.:.:.";}
								if (fields[0] == "./.") {value = ".:.:.:.";}
								if (fields[0] == "././.") {value = ".:.:.:.";}
								if (fields[0] == "./././.") {value = ".:.:.:.";}

								if (samplename == sample) {
								
									int treat_depth_threshold = threshold_depth;
									if (v_exome == 1)
									{
										if (threshold_depth_exome.find(pos) != threshold_depth_exome.end()) {treat_depth_threshold = threshold_depth_exome[pos];}
									}
									
									string newgenotype = "";
									newgenotype = treat_genotype(value,stoi(current_copy_number),gene,pos,treat_depth_threshold);
									if ((v_exome == 1) && (gene == "HLA-DQA1"))
									{
										newgenotype = treat_genotype_no_depth(value,stoi(current_copy_number),gene,pos);
									}
									if ((v_exome == 1) && (gene == "HLA-H"))
									{
										newgenotype = treat_genotype_no_depth(value,stoi(current_copy_number),gene,pos);
									}
																		if ((v_exome == 1) && (gene == "HLA-H"))
									if ((v_exome == 1) && (gene == "HLA-DQB1"))
									{
										newgenotype = treat_genotype_no_depth(value,stoi(current_copy_number),gene,pos);
									}
									
									if (homopol_sites.find(pos) != homopol_sites.end()) {
										newgenotype = treat_genotype_homopol(value,stoi(current_copy_number));
									}
									
									if (newgenotype != value)
									{
										string logvalue = sample + "\t" + to_string(pos) + "\t" + value + "\t" + newgenotype;
										LOG << logvalue << endl;
									}
									
									pair k = make_pair(pos,samplename );
									vcf_data[k] = newgenotype;
									
									newline.append("\t" + newgenotype);
									continue;
								}
								pair k = make_pair(pos,samplename );
								vcf_data[k] = value;
								newline.append("\t" + value);
														
							}
							TREATEDVCF << newline << endl;
						}
						
						TREATEDVCF.close();
						vcf.close();
						LOG.close();
			 


		  
						string vcfouttrimtreatednorm = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".normalized.vcf";
						cmd = v_bcftools + " norm -f " + v_ref + " -o " + vcfouttrimtreatednorm + " " + vcfouttrimtreated;
						string out = GetStdoutFromCommand(cmd.c_str());


						string phasetmp = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".for_phasing.vcf";
						string phasetmp_valid = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".for_phasing.valid.vcf";
						string hapcutfrags = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".for_phasing.HAIRS";
						string hapcutout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".for_phasing";
						string vcfhapoutchecked = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".phased.vcf";
						string vcfhapout = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".for_phasing.phased.VCF";



						if (current_copy_number == "2") 
						{
						
							cmd = v_bcftools + " view -s " + sample + " -o " + phasetmp + " " + vcfouttrimtreatednorm;
							GetStdoutFromCommand(cmd.c_str());
							
							ifstream phasing (phasetmp.c_str());
							ofstream phasedvalid;
							phasedvalid.open (phasetmp_valid .c_str());
							
							for( std::string line; getline( phasing, line ); )
							{
								if (line == "") {continue;}
								if (line.substr(0,2) == "##") 
								{
									phasedvalid << line << endl;
									continue;
								}
								
								if (line.substr(0,2) == "#C") 
								{
									phasedvalid << line << endl;
									sampleline = line;
									continue;
								}
								
								vector <string> data;
								boost::split(data,line,boost::is_any_of("\t"));
								
								vector <string> fields;
								boost::split(fields,data[9],boost::is_any_of(":"));
								
								vector <string> alleles;
								boost::split(alleles,fields[0],boost::is_any_of("/"));
								
								if (alleles[0] == ".") {continue;}
								if (alleles[1] == ".") {continue;}
								if (stoi(alleles[0]) >= 3) {continue;}
								if (stoi(alleles[1]) >= 3) {continue;}
								phasedvalid << line << endl;
								
							}
							phasing.close();
							phasedvalid.close();



							cmd = v_extracthairs + " --bam " + current_bam + " --VCF " + phasetmp_valid  + " --out " + hapcutfrags + " --mmq 50 --mbq 30 --indels 1 --triallelic 1 --ref " + v_ref;
							if (current_copy_number == "2")  {GetStdoutFromCommand(cmd.c_str()); }
							
							
							cmd = v_hapcut + " --fragments " + hapcutfrags + " --VCF " + phasetmp_valid + " --converge 20 --output " + hapcutout;
							if (current_copy_number == "2")  {GetStdoutFromCommand(cmd.c_str());}
							
							string vcfhapoutlog = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".phasing.log";

							
							if (fileExists(vcfhapout)) {
								
								ofstream phasedVCFcheck;
								phasedVCFcheck.open (vcfhapoutchecked .c_str());

								ofstream phasedVCFlog;
								phasedVCFlog.open (vcfhapoutlog .c_str());
								
								ifstream vcffile (vcfhapout.c_str());
								vector <string> subsamples;
								map <string,string> last_position_in_phasing_set;
								map <string,string> reads_per_het_position;
								map <string,string> ps_changes;

								for( std::string line; getline( vcffile, line ); )
								{
									if (line == "") {continue;}
									if (line.substr(0,2) == "##") {phasedVCFcheck << line << endl; continue;}
									if (line.substr(0,2) == "#C") 
									{
										phasedVCFcheck << line << endl; 
										boost::split(subsamples,line,boost::is_any_of("\t")); 
										continue;
									}
									vector <string> data;
									boost::split(data,line,boost::is_any_of("\t"));
									
									string pos = data[1];
									
									string format = data[8];
									map <string,int> format_list;
									vector <string> format_data;
									boost::split(format_data,format,boost::is_any_of(":"));
									int fa = 0;
									for (auto ft : format_data)
									{
										format_list[ft] = fa;
										fa++;
									}
									
									string info = data[9];
									vector <string> fields;
									boost::split(fields,info,boost::is_any_of(":"));

									string genotype = fields[format_list["GT"]];
									if (genotype.find("|") == std::string::npos) 
									{
										phasedVCFcheck << line << endl; 
										continue;
									}
									


									int ps_changed = 0;
									string ps = fields[format_list["PS"]];
									string old_ps = ps;
									if (ps_changes.find(ps) != ps_changes.end()) {
										ps = ps_changes[ps];
										ps_changed = 1;
									}
									if (ps == ".") {
										phasedVCFcheck << line << endl; 
										continue;
									}



									if (last_position_in_phasing_set.find(ps) == last_position_in_phasing_set.end()) 
									{
										last_position_in_phasing_set[ps] = pos;
										phasedVCFcheck << line << endl; 
										continue;
									}					




									string pq = ".";
									if (format_list.find("PQ") != format_list.end())
									{
										pq = fields[format_list["PQ"]];
									}
									
									string last_het = last_position_in_phasing_set[ps];
									string current_het = pos;

									string chrgene = chr_hg38[subgene];


									if (reads_per_het_position.find(current_het) == reads_per_het_position.end()) {
										string cmd = v_samtools + " mpileup --excl-flags SECONDARY  --min-MQ 40 --min-BQ 20 --output-QNAME -r " + chrgene + ":" + current_het + "-" + current_het + " " + current_bam;
										string out = GetStdoutFromCommand(cmd);


										vector <string> piledata;
										boost::split(piledata,out,boost::is_any_of("\n"));
										for (auto item : piledata)
										{
											if (item.substr(0,1) == "[") {continue;}
											vector <string> pilefield;
											boost::split(pilefield,item,boost::is_any_of("\t"));
											if (pilefield[1] == current_het) {
												reads_per_het_position[current_het] = pilefield[6];
											}
										}
									}


									if (reads_per_het_position.find(last_het) == reads_per_het_position.end()) {
										string cmd = v_samtools + " mpileup --excl-flags SECONDARY  --min-MQ 40 --min-BQ 20 --output-QNAME -r " + chrgene + ":" + last_het + "-" + last_het + " " + current_bam;
										string out = GetStdoutFromCommand(cmd);
										vector <string> piledata;
										boost::split(piledata,out,boost::is_any_of("\n"));
										for (auto item : piledata)
										{
											if (item.substr(0,1) == "[") {continue;}
											vector <string> pilefield;
											boost::split(pilefield,item,boost::is_any_of("\t"));
											if (pilefield[1] == last_het) {
												reads_per_het_position[last_het] = pilefield[6];
											}
										}
									}

									map <string,int> reads_on_last;
									vector <string> fields_on_last_vector;
									boost::split(fields_on_last_vector,reads_per_het_position[last_het],boost::is_any_of(",")); 
									for (auto item : fields_on_last_vector) {reads_on_last[item] = 1;}
									
									vector <string> fields_on_current_vector;
									boost::split(fields_on_current_vector,reads_per_het_position[current_het],boost::is_any_of(","));
									int common = 0;
									for (auto item : fields_on_current_vector) 
									{
										if (reads_on_last.find(item) != reads_on_last.end()) {common++;}
									}
									

									int min_read_count_for_phasing = (depthvalue * 0.1);
									if (min_read_count_for_phasing < 3) {min_read_count_for_phasing = 3;}

									if ((stoi(pq) >= 80) && (common > min_read_count_for_phasing)) 
									{
										if (ps_changed == 0) {
											phasedVCFcheck << line << endl; 
											last_position_in_phasing_set[ps] = pos;
											continue;
										}

										if (ps_changed == 1) {
											phasedVCFlog << sample << "\t" << pos << "\tphasing set replaced from " <<  old_ps << " to " << ps << ", PQ=" << pq << ", read_count=" << to_string(common) << endl;

											string newinfo = fields[format_list["GT"]];
											newinfo.append(":" + fields[format_list["DP"]]);
											newinfo.append(":" + fields[format_list["AD"]]);
											newinfo.append(":" + fields[format_list["PQ"]]);
											newinfo.append(":" + fields[format_list["PD"]]);
											newinfo.append(":" + ps);
											data[8] = "GT:DP:AD:PQ:PD:PS";

											phasedVCFcheck << data[0] << "\t" << data[1] << "\t" << data[2] << "\t" << data[3] << "\t" << data[4] << "\t" << data[5] << "\t" << data[6] << "\t" << data[7] << "\t" << data[8] << "\t" << newinfo << endl;
											last_position_in_phasing_set[ps] = pos;
											continue;
										}

									}


									if (ps_changed == 0) {
										phasedVCFlog << sample << "\t" << pos << "\tphasing set replaced from " <<  ps << " to " << pos << ", PQ=" << pq << ", read_count=" << to_string(common) << endl;

										ps_changes[ps] = pos;
										last_position_in_phasing_set[pos] = pos;
										ps = pos;

										string newinfo = fields[format_list["GT"]];
										newinfo.append(":" + fields[format_list["DP"]]);
										newinfo.append(":" + fields[format_list["AD"]]);
										newinfo.append(":" + fields[format_list["PQ"]]);
										newinfo.append(":" + fields[format_list["PD"]]);
										newinfo.append(":" + ps);
										data[8] = "GT:DP:AD:PQ:PD:PS";

										phasedVCFcheck << data[0] << "\t" << data[1] << "\t" << data[2] << "\t" << data[3] << "\t" << data[4] << "\t" << data[5] << "\t" << data[6] << "\t" << data[7] << "\t" << data[8] << "\t" << newinfo << endl;
									}

									if (ps_changed == 1) {
										phasedVCFlog << sample << "\t" << pos << "\tphasing set replaced from " <<  old_ps << " to " << pos << ", PQ=" << pq << ", read_count=" << to_string(common) << endl;

										ps_changes[old_ps] = pos;
										ps = pos;
										last_position_in_phasing_set[ps] = pos;

										string newinfo = fields[format_list["GT"]];
										newinfo.append(":" + fields[format_list["DP"]]);
										newinfo.append(":" + fields[format_list["AD"]]);
										newinfo.append(":" + fields[format_list["PQ"]]);
										newinfo.append(":" + fields[format_list["PD"]]);
										newinfo.append(":" + ps);
										data[8] = "GT:DP:AD:PQ:PD:PS";

										phasedVCFcheck << data[0] << "\t" << data[1] << "\t" << data[2] << "\t" << data[3] << "\t" << data[4] << "\t" << data[5] << "\t" << data[6] << "\t" << data[7] << "\t" << data[8] << "\t" << newinfo << endl;
									}

								}	
								
								vcffile.close();
								phasedVCFcheck.close();
								phasedVCFlog.close();
								
								
								ifstream vcfphased (vcfhapoutchecked.c_str());
								for( std::string line; getline( vcfphased, line ); )
								{
									if (line == "") {continue;}
									if (line.substr(0,2) == "##") 
									{
										continue;
									}
									if (line.substr(0,2) == "#C") 
									{
										continue;
									}
									vector <string> data;
									boost::split(data,line,boost::is_any_of("\t"));
									
									vector <string> format_names;
									boost::split(format_names,data[8],boost::is_any_of(":"));
									vector <string> fields;
									map <string,string> field_data;
									boost::split(fields,data[9],boost::is_any_of(":"));
									for (int a = 0; a < fields.size(); a++)
									{
										field_data[format_names[a]] = fields[a];
									}
									string newgenotype = field_data["GT"];
									newgenotype.append(":" + field_data["DP"]);
									newgenotype.append(":" + field_data["AD"]);
									newgenotype.append(":" + field_data["PS"]);
									
									pair <int,string> k = make_pair(stoi(data[1]),sample);
									vcf_data[k] = newgenotype;
								}
								vcfphased.close();
								
							}
						}
			
			
						// final
						string vcffinal = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".vcf";
						ofstream FINAL;
						FINAL.open (vcffinal.c_str());

						FINAL << headdata;
						
						FINAL << samples[0];
						for (int a = 1; a < samples.size(); a++)
						{
							FINAL << "\t" << samples[a];
						}
						
						FINAL << endl;
						
						for (auto item : snp_data)
						{
							int pos = item.first;
							string info = item.second;
							FINAL << info;
							
							for (int a = 9; a < samples.size(); a++)
							{
								string sample = samples[a];
								pair <int,string> k;
								k = make_pair(pos,sample);
								string value = vcf_data[k];
								FINAL << "\t" << value;
							}
							FINAL << endl;
						}
						FINAL.close();
						
						
						// Report
						
	
						map <pair<int,string>,string> sample_snp;
						map <pair<string,string>,string> sample_ps;
						map <pair<int,string>,string> ref_data;
						map <string,int> ref_names;
						map <pair<string,string>,string> ps_list;
						map <string,string> ps_positions;
						string chr;

						for (auto item : snp_data)
						{
							int pos = item.first;
							if (chr == "") 
							{
								vector <string> fields;
								boost::split(fields,item.second,boost::is_any_of("\t"));
								chr = fields[0];
							}
							
							for (int a = 9; a < samples.size(); a++)
							{
								string samplename = samples[a];
								
								pair <int,string> k = make_pair(pos,samplename);
								
								string genotype = vcf_data[k];
								vector <string> fields;
								boost::split(fields,genotype,boost::is_any_of(":"));
								
								pair <string,string> j;
								j = make_pair(samples[a],fields[3]);
								
								if (samples[a].find("ref_") != std::string::npos) {
									ref_data[k] = fields[0];
									ref_names[samplename] = 1;
								}
								else {
									sample_snp[k] = fields[0];

									sample_ps[j].append("," + fields[3]);
									string ps = fields[3];
									if (fields[3] == ".") {ps = to_string(pos);} // aqui estava sem o to_string;
									pair <string,string> l;
									l = make_pair(samplename,ps);
									ps_list[l].append("," + to_string(pos));
									ps_positions[samples[a]].append(","+ps);
								}
							}
						
						}

					
					    vector <string> selected_alleles;
						map <int,string> allele_dif;

						if ((cn != "0") && (cn != "4")) {
				
							for (auto refs : ref_names)
							{
								string ref = refs.first;
								int tested = 0;
								int valid = 0;
								
								for (auto data : snp_data)
								{
									int pos = data.first;

									pair <int,string> k;
									k = make_pair(pos,ref);
									string reference = ref_data[k];
									if (reference == ".") {continue;}
									k = make_pair(pos,sample);
									string genotype = sample_snp[k];
									boost::replace_all(genotype, "|", "/");
									vector <string> alleles;
									boost::split(alleles,genotype,boost::is_any_of("/"));
									
									float ok = 0;
									float miss = 0;
									for (auto test : alleles)
									{
										if (test == reference) {ok++;}
										if (test == ".") {miss++; }
										
									}
									if (ok > 0) {tested++; valid++; continue;}
									if ((ok == 0) && (miss > 0)){tested++; valid++; continue;}
									tested++;
								}
								int dif = tested - valid;
								allele_dif[dif].append("," + ref);
							}
							
							for (auto data : allele_dif)
							{
								string list = data.second;
								vector <string> sub;
								boost::split(sub,list,boost::is_any_of(","));
								for (auto item : sub)
								{
									if (item == "") {continue;}
									selected_alleles.push_back(item);
								}
								if (selected_alleles.size() >= 200) {break;}
							}
					}
					

					map <float,string> results_ratio;
					map <int,string> results_dif;
					map <string,string> three_to_four;

/*					
					if (cn == "0") {
						string res = sample + "\t" + cn + "\t" + chr + "\t" + nullallele + "\t" + nullallele + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
						results_ratio[1] = res;
						results_dif[0] = res;
					}

					
					if (cn == "4") {
						string res = sample + "\t" + cn + "\t" + chr + "\t" + unresolved + "\t" + unresolved + "\t" + unresolved + "\t" + unresolved + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
						results_ratio[1] = res;
						results_dif[0] = res;
					}
*/								
					
					if (cn == "2")
					{
						
						vector <string> main_combination_list;
						map <string,int> used;
						for (auto itemA : ref_names)
						{
							for (auto itemB : ref_names)
							{
								if (used.find(itemB.first) != used.end()) {continue;}
								string comb = itemA.first + "\t" + itemB.first;
								main_combination_list.push_back(comb);
							}
							used[itemA.first] = 1;
						}

						for (auto comb : main_combination_list)
						{
							
							vector <string> data;
							boost::split(data,comb,boost::is_any_of("\t"));
							string alleleA = data[0];
							string alleleB = data[1];
							
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleA) == selected_alleles.end())
							{
								continue;
							}
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleB) == selected_alleles.end())
							{
								continue;
							}
							
							float tested = 0;
							float miss = 0;
							float valid = 0;
							string miss_list = "";
							string error_list = "";

							string ps_positions_str = ps_positions[sample];
							map <string,int> ps_positions_map_nonredunt;
							vector <string> tmp;
							boost::split(tmp,ps_positions_str,boost::is_any_of(","));

							for (auto item : tmp)
							{
								if (item == "") {continue;}
								ps_positions_map_nonredunt[item] = 1;
							}
							ps_positions_str = "";
							for (auto item : ps_positions_map_nonredunt)          
							{
								ps_positions_str.append("," + item.first);
							}
							ps_positions_str = ps_positions_str.substr(1);          


							vector <string> ps_positions_list;
							boost::split(ps_positions_list,ps_positions_str,boost::is_any_of(","));
							
							for (auto ps : ps_positions_list)
							{
								string subsample = sample;
								
								pair <string,string> t;
								t = make_pair(subsample,ps);
								string pos = ps_list[t];
											
										   
								vector <string> positions;
								string substrpos = pos.substr(1);
								boost::split(positions,substrpos,boost::is_any_of(","));
								
								
								string h1s = "";
								string h2s = "";
								string h1r = "";
								string h2r = "";
								for (auto linked : positions)
								{
									int position = stoi(linked);
									pair <int,string> k;
									k = make_pair(position,sample);
									string snp = sample_snp[k];
									vector <string> alleles;
									if (snp == ".") {snp = "./.";}
									boost::replace_all(snp, "|", "/");
									boost::split(alleles,snp,boost::is_any_of("/"));
									h1s.append("," + alleles[0]);
									h2s.append("," + alleles[1]);
									
									k = make_pair(position,alleleA);
									string nucA = ref_data[k];
									k = make_pair(position,alleleB);
									string nucB = ref_data[k];
									h1r.append("," + nucA);
									h2r.append("," + nucB);
								}
								
								vector <string> h1sample;
								string subh1s = h1s.substr(1);
								string subh2s = h2s.substr(1);
								string subh1r = h1r.substr(1);
								string subh2r = h2r.substr(1);

								boost::split(h1sample,subh1s,boost::is_any_of(","));
								vector <string> h2sample;
								boost::split(h2sample,subh2s,boost::is_any_of(","));
								vector <string> h1ref;
								boost::split(h1ref,subh1r,boost::is_any_of(","));
								vector <string> h2ref;
								boost::split(h2ref,subh2r,boost::is_any_of(","));
								
								
								if (h1sample.size() == 1)
								{
									if ((h1ref[0] == ".") && (h2ref[0] == "."))    {continue;}
									if ((h1sample[0] == ".") && (h2sample[0] == "."))    {miss++; miss_list.append(";" + positions[0]);continue;}
									if ((h1sample[0] == ".") || (h2sample[0] == "."))    {miss++; miss_list.append(";" + positions[0]);}
									if ((h1sample[0] != ".") || (h2sample[0] != "."))    {tested ++;}
									
									if ((h1ref[0] == h1sample[0]) && (h2ref[0] == h2sample[0])){valid++;continue;}
									if ((h1ref[0] == h2sample[0]) && (h2ref[0] == h1sample[0])){valid++;continue;}

									if (((h1ref[0] == ".") || (h2ref[0] == ".")) && ((h1sample[0] == ".") || (h2sample[0] == "."))){valid++;continue;}
									if (h1ref[0] == ".") {    if ((h2ref[0] == h1sample[0]) || (h2ref[0] == h2sample[0])){valid++;continue;}     }
									if (h2ref[0] == ".") {    if ((h1ref[0] == h1sample[0]) || (h1ref[0] == h2sample[0])){valid++;continue;}     }
									if (h1sample[0] == ".") {    if ((h2sample[0] == h1ref[0]) || (h2sample[0] == h2ref[0])){valid++;continue;}     }
									if (h2sample[0] == ".") {    if ((h1sample[0] == h1ref[0]) || (h1sample[0] == h2ref[0])){valid++;continue;}     }
									
									error_list.append(";" + positions[0]);
								}
								
								if (h1sample.size() > 1)
								{
									float validfor = 0;
									float validrev = 0;
									string error_list_for = "";
									string error_list_rev = "";
									
									for (int a = 0; a < h1sample.size();a++)
									{
										if ((h1ref[a] == ".") && (h2ref[a] == "."))    {continue;}
										
										if ((h1sample[a] == ".") && (h2sample[a] == "."))    {miss++; miss_list.append(";" + positions[a]);continue;}
										
										if ((h1sample[a] == ".") || (h2sample[a] == "."))    {miss++; miss_list.append(";" + positions[a]);}
										
										if ((h1sample[a] != ".") || (h2sample[a] != "."))    {tested ++;}
										
										if ((h1ref[a] != ".") && (h2ref[a] != ".")) {
											if ((h1ref[a] == h1sample[a]) && (h2ref[a] == h2sample[a])){validfor++;}
												else {error_list_for.append(";" + positions[a]);}
												
												
											
											if ((h1ref[a] == h2sample[a]) && (h2ref[a] == h1sample[a])){validrev++;}
												else {error_list_rev.append(";" + positions[a]);}
											

											continue;
										}
										
										if ((h1ref[a] != ".") && (h2ref[a] == ".")) {
											if ((h1ref[a] == h1sample[a]) || (h1ref[a] == h2sample[a])){validfor++;validrev++;continue;}
											else {error_list_for.append(";" + positions[a]);error_list_rev.append(";" + positions[a]); continue;}
										}

										if ((h1ref[a] == ".") && (h2ref[a] != ".")) {
											if ((h2ref[a] == h1sample[a]) || (h2ref[a] == h2sample[a])){validfor++;validrev++;continue;}
											else {error_list_for.append(";" + positions[a]);error_list_rev.append(";" + positions[a]);continue;}
										}
										
									}
									
									if (validfor >= validrev)
									{
										valid = valid + validfor;
										error_list.append(error_list_for);
									}
									if (validfor < validrev)
									{
										valid = valid + validrev;
										error_list.append(error_list_rev);
									}
								}
				
							}
							float ratio = (valid / tested);
							int dif = tested - valid;

							if (miss_list == "") {miss_list = ",none";}
							miss_list = miss_list.substr(1);

							if (error_list == "") {error_list = ",none";}
							error_list = error_list.substr(1);
							
							
							if (v_cds == 1)
							{
								
								if (alleleA != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleA,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >=2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleA.substr((alleleA.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleA.substr((alleleA.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleA.substr((alleleA.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleA.substr((alleleA.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleA;}
									alleleA = newallele;
								}
								
								if (alleleB != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleB,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >=2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleB.substr((alleleB.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleB.substr((alleleB.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleB.substr((alleleB.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleB.substr((alleleB.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleB;}
									alleleB = newallele;
								}
							
							}
							
							
							string similar = "";
							if (v_customize == 1)
							{
								string subA = alleleA;
								string subB = alleleB;
								boost::replace_all(subA, "ref_", "");
								boost::replace_all(subB, "ref_", "");
								if (list_off_identical_calls.find(subA) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subA]);}
								if (subB != subA) {
									if (list_off_identical_calls.find(subB) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subB]);}
								}								
								if (similar != "") {similar = similar.substr(2);}
								if (similar == "") {similar = "-";}
							}

							string res = sample + "\t" + cn + "\t" + chr + "\t" + alleleA + "\t" + alleleB + "\tNA\tNA\t" + to_string(int(tested)) + "\t" + to_string(int(valid)) + "\t" + error_list + "\t" + to_string(int(miss)) + "\t" + miss_list + "\t" + to_string(ratio) + "\t" + similar + "\n";
							results_ratio[ratio].append(res);
							results_dif[dif].append(res);
							//break;
						}// end looop combinations
						
					} // end 2 copies
					
					
					if (cn == "1") 
					{
					   
						for (auto comb : ref_names)
						{
							string alleleA = comb.first;
							
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleA) == selected_alleles.end())
							{
								continue;
							}
							
							float tested = 0;
							float miss = 0;
							float valid = 0;
							string miss_list = "";
							string error_list = "";
							

							string ps_positions_str = ps_positions[sample];
							map <string,int> ps_positions_map_nonredunt;
							vector <string> tmp;
							boost::split(tmp,ps_positions_str,boost::is_any_of(","));

							for (auto item : tmp)
							{
								if (item == "") {continue;}
								ps_positions_map_nonredunt[item] = 1;
							}
							ps_positions_str = "";
							for (auto item : ps_positions_map_nonredunt)          
							{
								ps_positions_str.append("," + item.first);
							}
							ps_positions_str = ps_positions_str.substr(1);          
							
							vector <string> ps_positions_list;
							boost::split(ps_positions_list,ps_positions_str,boost::is_any_of(","));
							
							for (auto ps : ps_positions_list)
							{
								string subsample = sample;
								
								pair <string,string> t;
								t = make_pair(subsample,ps);
								string pos = ps_list[t];

								vector <string> positions;
								string substringpos = pos.substr(1);
								boost::split(positions,substringpos,boost::is_any_of(","));

								
								string h1s = "";
								string h1r = "";
								for (auto linked : positions)
								{
									int position = stoi(linked);
									pair <int,string> k;
									k = make_pair(position,sample);
									string snp = sample_snp[k];
									h1s.append("," + snp);
									
									k = make_pair(position,alleleA);
									string nucA = ref_data[k];
									h1r.append("," + nucA);
								}
								
								vector <string> h1sample;
								string subh1s = h1s.substr(1);
								string subh1r = h1r.substr(1);

								boost::split(h1sample,subh1s,boost::is_any_of(","));
								vector <string> h1ref;
								boost::split(h1ref,subh1r,boost::is_any_of(","));
								
								if (h1sample.size() == 1)
								{
									if (h1ref[0] == ".")     {continue;}
									if (h1sample[0] == ".")    {miss++; miss_list.append(";" + positions[0]);continue;}
									if (h1sample[0] != ".") {tested ++;}
									
									if (h1ref[0] == h1sample[0]){valid++;continue;}
									error_list.append(";" + positions[0]);
								}
								
								
							}
							float ratio = (valid / tested);
							int dif = tested - valid;
							
							if (miss_list == "") {miss_list = ",none";}
							miss_list = miss_list.substr(1);
							
							if (error_list == "") {error_list = ",none";}
							error_list = error_list.substr(1);
							
							
							if (v_cds == 1)
							{
								
								if (alleleA != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleA,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >= 2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleA.substr((alleleA.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleA.substr((alleleA.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleA.substr((alleleA.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleA.substr((alleleA.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleA;}
									alleleA = newallele;
								}
							
							}

							string similar = "";
							if (v_customize == 1)
							{
								string subA = alleleA;
								boost::replace_all(subA, "ref_", "");
								if (list_off_identical_calls.find(subA) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subA]);}
								if (similar != "") {similar = similar.substr(2);}
								if (similar == "") {similar = "-";}
							}
							
							string res = sample + "\t" + cn + "\t" + chr + "\t" + alleleA + "\t" + nullallele + "\tNA\tNA\t" + to_string(int(tested)) + "\t" + to_string(int(valid)) + "\t" + error_list + "\t" + to_string(int(miss)) + "\t" + miss_list + "\t" + to_string(ratio) + "\t" + similar + "\n";
							results_ratio[ratio].append(res);
							results_dif[dif].append(res);
							//break;
						}// end looop combinations
						
					} //end 1 copy
					
					
					if (cn == "3") 
					{
						
						vector <string> main_combination_list_3cp;
						map <string,int> used;
						for (auto itemA : ref_names)
						{
							for (auto itemB : ref_names)
							{
								
								for (auto itemC : ref_names)
								{
									string comb = itemA.first + "\t" + itemB.first + "\t" + itemC.first;
									if (used.find(comb) != used.end()) {continue;}
									
									main_combination_list_3cp.push_back(comb);
									used[comb] = 1;

									comb = itemA.first + "\t" + itemC.first + "\t" + itemB.first;
									used[comb] = 1;
									
									comb = itemB.first + "\t" + itemA.first + "\t" + itemC.first;
									used[comb] = 1;

									comb = itemB.first + "\t" + itemC.first + "\t" + itemA.first;
									used[comb] = 1;

									comb = itemC.first + "\t" + itemA.first + "\t" + itemB.first;
									used[comb] = 1;

									comb = itemC.first + "\t" + itemB.first + "\t" + itemA.first;
									used[comb] = 1;

								}
							}
						}

						debug_message("End loading 3 x 3 combinations");
						
						for (auto comb : main_combination_list_3cp)
						{
							vector <string> data;
							boost::split(data,comb,boost::is_any_of("\t"));
							string alleleA = data[0];
							string alleleB = data[1];
							string alleleC = data[2];
							
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleA) == selected_alleles.end())
							{
								continue;
							}
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleB) == selected_alleles.end())
							{
								continue;
							}
							if (std::find(selected_alleles.begin(), selected_alleles.end(), alleleC) == selected_alleles.end())
							{
								continue;
							}
							
							float tested = 0;
							float miss = 0;
							float valid = 0;
							string miss_list = "";
							string error_list = "";


							string ps_positions_str = ps_positions[sample];
							map <string,int> ps_positions_map_nonredunt;
							vector <string> tmp;
							boost::split(tmp,ps_positions_str,boost::is_any_of(","));

							for (auto item : tmp)
							{
								if (item == "") {continue;}
								ps_positions_map_nonredunt[item] = 1;
							}
							ps_positions_str = "";
							for (auto item : ps_positions_map_nonredunt)          
							{
								ps_positions_str.append("," + item.first);
							}
							ps_positions_str = ps_positions_str.substr(1);          


							
							vector <string> ps_positions_list;
							boost::split(ps_positions_list,ps_positions_str,boost::is_any_of(","));
						
						for (auto ps : ps_positions_list)
						{
							string subsample = sample;
							
							pair <string,string> t;
							t = make_pair(subsample,ps);
							string pos = ps_list[t];


								vector <string> positions;
								string substrpos = pos.substr(1);
								boost::split(positions,substrpos,boost::is_any_of(","));
								
								string h1s = "";
								string h2s = "";
								string h3s = "";
								string h1r = "";
								string h2r = "";
								string h3r = "";
								for (auto linked : positions)
								{
									int position = stoi(linked);
									pair <int,string> k;
									k = make_pair(position,sample);
									string snp = sample_snp[k];
									vector <string> alleles;
									if (snp == ".") {snp = "././.";}
									boost::replace_all(snp, "|", "/");
									boost::split(alleles,snp,boost::is_any_of("/"));
									h1s.append("," + alleles[0]);
									h2s.append("," + alleles[1]);
									h3s.append("," + alleles[2]);
									
									k = make_pair(position,alleleA);
									string nucA = ref_data[k];
									k = make_pair(position,alleleB);
									string nucB = ref_data[k];
									k = make_pair(position,alleleC);
									string nucC = ref_data[k];
									h1r.append("," + nucA);
									h2r.append("," + nucB);
									h3r.append("," + nucC);
								}
								
								vector <string> h1sample;
								
								string subh1s = h1s.substr(1);
								string subh2s = h2s.substr(1);
								string subh3s = h3s.substr(1);
								string subh1r = h1r.substr(1);
								string subh2r = h2r.substr(1);
								string subh3r = h3r.substr(1);



								boost::split(h1sample,subh1s,boost::is_any_of(","));
								vector <string> h2sample;
								boost::split(h2sample,subh2s,boost::is_any_of(","));
								vector <string> h3sample;
								boost::split(h3sample,subh3s,boost::is_any_of(","));
								vector <string> h1ref;
								boost::split(h1ref,subh1r,boost::is_any_of(","));
								vector <string> h2ref;
								boost::split(h2ref,subh2r,boost::is_any_of(","));
								vector <string> h3ref;
								boost::split(h3ref,subh3r,boost::is_any_of(","));
								
								
								if (h1sample.size() == 1)
								{
									if (((h1ref[0] == ".") && (h2ref[0] == ".")) && (h3ref[0] == "."))    {continue;}
									if (((h1sample[0] == ".") && (h2sample[0] == ".")) && (h3sample[0] == "."))    {miss++; miss_list.append(";" + positions[0]);continue;}
									if (((h1sample[0] == ".") || (h2sample[0] == ".")) || (h3sample[0] == "."))    {miss++; miss_list.append(";" + positions[0]);}
									if (((h1sample[0] != ".") || (h2sample[0] != ".")) || (h3sample[0] != "."))    {tested ++;}

									
									if (((h1ref[0] == h1sample[0]) && (h2ref[0] == h2sample[0])) && (h3ref[0] == h3sample[0])){valid++;continue;}
									if (((h1ref[0] == h1sample[0]) && (h2ref[0] == h3sample[0])) && (h3ref[0] == h2sample[0])){valid++;continue;}
			
									if (((h1ref[0] == h2sample[0]) && (h2ref[0] == h1sample[0])) && (h3ref[0] == h3sample[0])){valid++;continue;}
									if (((h1ref[0] == h2sample[0]) && (h2ref[0] == h3sample[0])) && (h3ref[0] == h1sample[0])){valid++;continue;}
			
									if (((h1ref[0] == h3sample[0]) && (h2ref[0] == h1sample[0])) && (h3ref[0] == h2sample[0])){valid++;continue;}
									if (((h1ref[0] == h3sample[0]) && (h2ref[0] == h2sample[0])) && (h3ref[0] == h1sample[0])){valid++;continue;}
									
									
									int countmissref = 0;
									if (h1ref[0] == ".") {countmissref++;}
									if (h2ref[0] == ".") {countmissref++;}
									if (h3ref[0] == ".") {countmissref++;}
									int countmisssample = 0;
									if (h1sample[0] == ".") {countmisssample++;}
									if (h2sample[0] == ".") {countmisssample++;}
									if (h3sample[0] == ".") {countmisssample++;}
									
									if ((countmissref == 2) || (countmisssample == 2)) {valid++;continue;}
									
									
				
									map <string,int> sample_alleles;
									map <string,int> ref_alleles;
									
									if (h1sample[0] != ".") {sample_alleles[h1sample[0]]++;}
									if (h2sample[0] != ".") {sample_alleles[h2sample[0]]++;}
									if (h3sample[0] != ".") {sample_alleles[h3sample[0]]++;}
									
									if (h1ref[0] != ".") {ref_alleles[h1ref[0]]++;}
									if (h2ref[0] != ".") {ref_alleles[h2ref[0]]++;}
									if (h3ref[0] != ".") {ref_alleles[h3ref[0]]++;}
									
									int overlap = 0;
									for (auto item : sample_alleles)
									{
										if (ref_alleles.find(item.first) != ref_alleles.end()) {overlap++;}
									}
									
								
									if ((countmissref == 0) && (countmisssample == 0)) {overlap = 0;}
									
									if (overlap > 0) {valid++;continue;    }
									
									error_list.append(";" + positions[0]);
								}
								
								
								if (h1sample.size() > 1)
								{
									for (int a = 0; a < h1sample.size();a++)
									{
										
										if (((h1ref[a] == ".") && (h2ref[a] == ".")) && (h3ref[a] == "."))    {continue;}
										if (((h1sample[a] == ".") && (h2sample[a] == ".")) && (h3sample[a] == "."))    {miss++; miss_list.append(";" + positions[a]);continue;}
										if (((h1sample[a] == ".") || (h2sample[a] == ".")) || (h3sample[a] == "."))    {miss++; miss_list.append(";" + positions[a]);}
										if (((h1sample[a] != ".") || (h2sample[a] != ".")) || (h3sample[a] != "."))    {tested ++;}
			
										if (((h1ref[a] == h1sample[a]) && (h2ref[a] == h2sample[a])) && (h3ref[a] == h3sample[a])){valid++;continue;}
										if (((h1ref[a] == h1sample[a]) && (h2ref[a] == h3sample[a])) && (h3ref[a] == h2sample[a])){valid++;continue;}
										
										if (((h1ref[a] == h2sample[a]) && (h2ref[a] == h1sample[a])) && (h3ref[a] == h3sample[a])){valid++;continue;}
										if (((h1ref[a] == h2sample[a]) && (h2ref[a] == h3sample[a])) && (h3ref[a] == h1sample[a])){valid++;continue;}
										
										if (((h1ref[a] == h3sample[a]) && (h2ref[a] == h1sample[a])) && (h3ref[a] == h2sample[a])){valid++;continue;}
										if (((h1ref[a] == h3sample[a]) && (h2ref[a] == h2sample[a])) && (h3ref[a] == h1sample[a])){valid++;continue;}
			
									}
								}
								
							}
							float ratio = (valid / tested);
							int dif = tested - valid;
							
							if (miss_list == "") {miss_list = ",none";}
							miss_list = miss_list.substr(1);
							
							if (error_list == "") {error_list = ",none";}
							error_list = error_list.substr(1);
							
							
							if (v_cds == 1)
							{
							
								if (alleleA != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleA,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >= 2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleA.substr((alleleA.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleA.substr((alleleA.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleA.substr((alleleA.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleA.substr((alleleA.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleA;}
									alleleA = newallele;
								}
								
								if (alleleB != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleB,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >= 2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleB.substr((alleleB.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleB.substr((alleleB.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleB.substr((alleleB.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleB.substr((alleleB.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleB;}
									alleleB = newallele;
								}
								
								if (alleleC != "")
								{
									string newallele = "";
									vector <string> fields;
									boost::split(fields,alleleC,boost::is_any_of(":"));
									newallele = fields[0];
									if (fields.size() >= 2) {newallele.append(":" + fields[1]);}
									if ((gene != "MICA") && (gene != "MICB"))
									{
										if (fields.size() >= 3) {newallele.append(":" + fields[2]);}
									}										
									if ((alleleC.substr((alleleC.length()-1),1) == "N") &&  (newallele.substr((newallele.length()-1),1) != "N")) {newallele.append("N");}
									if ((alleleC.substr((alleleC.length()-1),1) == "S") &&  (newallele.substr((newallele.length()-1),1) != "S")) {newallele.append("S");}
									if ((alleleC.substr((alleleC.length()-1),1) == "L") &&  (newallele.substr((newallele.length()-1),1) != "L")) {newallele.append("L");}
									if ((alleleC.substr((alleleC.length()-1),1) == "Q") &&  (newallele.substr((newallele.length()-1),1) != "Q")) {newallele.append("Q");}
									if (three_to_four.find(newallele) == three_to_four.end()) {three_to_four[newallele] = alleleC;}
									alleleC = newallele;
								}
							
							}

							string similar = "";
							if (v_customize == 1)
							{
								string subA = alleleA;
								boost::replace_all(subA, "ref_", "");
								string subB = alleleB;
								boost::replace_all(subB, "ref_", "");
								string subC = alleleC;
								boost::replace_all(subC, "ref_", "");
								if (list_off_identical_calls.find(subA) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subA]);}
								if (subB != subA){
									if (list_off_identical_calls.find(subB) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subB]);}
								}
								if ((subC != subA) && (subC != subB)){
									if (list_off_identical_calls.find(subC) != list_off_identical_calls.end()) {similar.append("; " + list_off_identical_calls[subC]);}
								}
								if (similar != "") {similar = similar.substr(2);}
								if (similar == "") {similar = "-";}
							}

							
							string res = sample + "\t" + cn + "\t" + chr + "\t" + alleleA + "\t" + alleleB + "\t" + alleleC + "\tNA\t" + to_string(int(tested)) + "\t" + to_string(int(valid)) + "\t" + error_list + "\t" + to_string(int(miss)) + "\t" + miss_list + "\t" + to_string(ratio) + "\t" + similar + "\n";
							results_ratio[ratio].append(res);
							results_dif[dif].append(res);

							//break;
						}// end looop combinations
					  
					} // end 3 copies
					
					
					
					
						ofstream report;
						string outrep = v_output_adjusted + gene + "/reports/" + sample + "." + gene + ".txt";
						string outrepcopy = v_output_adjusted + gene + "/samples/" + sample + "/" + sample + "." + gene + ".txt";
						report.open (outrep.c_str());
						
						report << "Sample\tCopy_number\tChr\tAllele_A\tAllele_B\tAllele_C\tAllele_D\tTested_genotypes\tValid_genotypes\tMismatches\tMissed_genotypes\tMissed_list\tRatio\tNotes" << endl;
						
						for (auto iter : results_dif){
							string res = iter.second;
							boost::replace_all(res, "ref_", "");
							report << res;
						}
						report.close();
			
						mtx_genotype.lock();
						cmd = "cp " + outrep + " " + outrepcopy;
						GetStdoutFromCommand(cmd);
						mtx_genotype.unlock();


						if ((v_do_plots == 1) && ((current_copy_number == "2") || (current_copy_number == "1") ))
						{
							mtx_genotype.lock();
							cmd = "mkdir " + v_output_adjusted + gene + "/samples/" + sample + "/plots/";
							GetStdoutFromCommand(cmd.c_str());
							mtx_genotype.unlock();

							map <string,int> combinations_for_plot;
							map <string,int> alleles_for_plot;
							int count_plot = 0;

							for (auto iter : results_dif){
								string res = iter.second;

								vector <string> lines;
								boost::split(lines,res,boost::is_any_of("\n"));

								for (auto value : lines)
								{
									if (value == "") {continue;}
									boost::replace_all(value, "ref_", "");
									vector <string> data;
									boost::split(data,value,boost::is_any_of("\t"));
									if (data[8] == "NA") {continue;}

									alleles_for_plot[data[3]] = 1;
  									alleles_for_plot[data[4]] = 1;
									combinations_for_plot[data[3] + "\t" + data[4]] = 1;
									count_plot++;
									if (count_plot == 10) {break;}
								}
								break;
							}

							for (auto value : combinations_for_plot)
							{
								vector <string> data;
								boost::split(data,value.first,boost::is_any_of("\t"));
								string alleleA = data[0];
								string alleleB = data[1];

								string alleleAsub = alleleA;
								string alleleBsub = alleleB;

								boost::replace_all(alleleAsub, "*", "_");
								boost::replace_all(alleleAsub, ":", "_");
								boost::replace_all(alleleBsub, "*", "_");
								boost::replace_all(alleleBsub, ":", "_");

								string outrefplot = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".fas";


								ofstream refplot;
								refplot.open (outrefplot.c_str());

								if ((v_full == 1) || (v_customize == 1))
								{
									refplot << ">" << alleleA << endl;
									string refseq = refseqs["ref_" + alleleA];
									refplot << refseq << endl;
								}
								
								if ((v_full == 0) && (v_customize == 0))
								{
									string newid = three_to_four["ref_" + alleleA];
									boost::replace_all(newid, "ref_", "");
									refplot << ">" << newid << endl;
									string refseq = refseqs[three_to_four["ref_" + alleleA]];
									refplot << refseq << endl;
								}

								if ((alleleA != alleleB) && (alleleB.find("null") == std::string::npos) )
								{	
									if ((v_full == 1) || (v_customize == 1))
									{
										refplot << ">" << alleleB << endl;
										string refseq = refseqs["ref_" + alleleB];
										refplot << refseq << endl;
									}
									if ((v_full == 0) && (v_customize == 0))
									{
										string newid = three_to_four["ref_" + alleleB];
										boost::replace_all(newid, "ref_", "");
										refplot << ">" << newid << endl;
										string refseq = refseqs[three_to_four["ref_" + alleleB]];
										refplot << refseq << endl;
									}								
							
								}
								refplot.close();

								cmd = v_samtools + " faidx " + outrefplot;
								GetStdoutFromCommand(cmd);
								
								map <string,int> valid_reads;
                  

								cmd = v_samtools + " view -L " + bed_file + " " + current_bam;
								string outsamaligned = GetStdoutFromCommand(cmd);
								valid_reads.clear();
								vector <string> aligned_data;
								boost::split(aligned_data,outsamaligned,boost::is_any_of("\n"));
								for (auto item : aligned_data) {
									if (item == "") {continue;}
									if (item.substr(0,1) == "[") {continue;}
									vector <string> sub;
									boost::split(sub,item,boost::is_any_of("\t"));
									if (sub.size() <= 2) {continue;}
									if (sub[1] == "4") {continue;}
									int flag = 1000;

									try {
											size_t pos = 0;
											int parsed = std::stof(sub[1], &pos);

											if (pos == sub[1].length()) {
												flag = parsed;
											}
										} catch (const std::exception&) {
											continue;
										}

									if (flag >= 256){continue;}
									valid_reads[sub[0]] = 1;
								}


								
								string fastqfiles = "";
								for (auto file : valid_fastq) {fastqfiles.append(" " + file);}
								

								string outsam = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".sam";
								


								if (v_nanopore == 0)
								{
									cmd = v_minimap + " -x sr -a -y -Y --MD -o " + outsam + " " + outrefplot + fastqfiles;
								}
								
								if (v_nanopore == 1)
								{
									cmd = v_minimap + " -x map-ont -a -y -Y --MD -o " + outsam + " " + outrefplot + fastqfiles;
								}
								

								GetStdoutFromCommand(cmd);

								vector <string> samdata;
								ifstream samoriginal(outsam.c_str());
								for( std::string line; getline( samoriginal, line ); )
								{
									if (line == "") {continue;}
									if (line.substr(0,1) == "@") {samdata.push_back(line); continue;}
									vector <string> sub;
									boost::split(sub,line,boost::is_any_of("\t"));
									if (sub[1] == "4") {continue;}
									if (sub[1] == "77") {continue;}
									if (sub[1] == "141") {continue;}
									if (sub[1] == "69") {continue;}
									if (sub[1] == "133") {continue;}
									if (sub[1] == "8") {continue;}

									if (sub[2] == "*") {continue;}
									
									if (sub[4] == "0") {
										sub[4] = "1";
									}
									
									if (valid_reads.find(sub[0]) != valid_reads.end())
									{
										string newstr = sub[0];
										for (int a = 1; a < sub.size(); a++) {newstr.append("\t" + sub[a]);}
										samdata.push_back(newstr);
										continue;
									}
									
									if (valid_reads.find(sub[0]) == valid_reads.end())
									{
										
										int flag = stoi(sub[1]);
										
										if (flag >= 256)
										{
											samdata.push_back(line);
											continue;
										}
										
										flag = flag + 256;
										sub[1] = to_string(flag);
										string newstr = sub[0];
										for (int a = 1; a < sub.size(); a++) {newstr.append("\t" + sub[a]);}
										samdata.push_back(newstr);
										continue;
									}
								}
								samoriginal.close();
								removefile(outsam,v_debug);
								

								string outsamnew = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".sam";
								string outbamnew = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".bam";
								string outpile = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".pileup.txt";
								string covreportfile = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".coverage_report.txt";
								string png = v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".png";
								string Rsc = v_db + "/genotype/plot_full.R";						



								// creating gene structure
								string genestr = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.structure.txt";

								string genestrout = "";
								if ((v_full == 1) || (v_customize == 1)) {genestrout =  v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".full.plot.structure.txt";}
								if ((v_full == 0) && (v_customize == 0)) {genestrout =  v_output_adjusted + gene + "/samples/" + sample + "/plots/" + sample + "." + alleleAsub + "_vs_" + alleleBsub + ".cds.plot.structure.txt";}

								ifstream struct_gene(genestr.c_str());
								vector <string> structurelines;

								string newidA = alleleA;
								if ((v_full == 0) && (v_customize == 0))
								{
									newidA = three_to_four["ref_" + alleleA];
									boost::replace_all(newidA, "ref_", "");
								}
								
								string newidB = alleleB;
								if ((v_full == 0) && (v_customize == 0))
								{
									newidB = three_to_four["ref_" + alleleB];
									boost::replace_all(newidB, "ref_", "");
								}

								for( std::string line; getline( struct_gene, line ); )
								{
									if (line == "") {continue;}
									vector <string> sub;
									boost::split(sub,line,boost::is_any_of("\t"));
									if ((sub[0] == newidA) || (sub[0] == newidB))
									{
										structurelines.push_back(line);
									}
								}
								struct_gene.close();


								ofstream struct_gene_out;
								struct_gene_out.open (genestrout.c_str());

								if ((v_full == 1) || (v_customize == 1)) 
								{
									for (auto item : structurelines)
									{
										boost::replace_all(item , "Exon", "Ex");
										boost::replace_all(item , "Intron", "In");
										struct_gene_out << item << endl;
									}

								}

								map <pair<string,int>,int> convert_position;
								map <string,int> last_structure_position;
								if ((v_full == 0) && (v_customize == 0))
								{
									for (auto item : structurelines)
									{
										if (item == "") {continue;}
										vector <string> data;
										boost::split(data,item,boost::is_any_of("\t"));
										string allele = data[0];
										string region = data[1];
										
										if (region.find("Exon") == std::string::npos) {continue;}
										boost::replace_all(region, "Exon", "Ex");

										int start = stoi(data[2]);
										int end = stoi(data[3]);
										if (last_structure_position.find(allele) == last_structure_position.end()) {last_structure_position[allele] = 1;}
										for (int a = start; a <= end; a++)
										{
											pair <string,int> k = make_pair(allele,a);

											convert_position[k] = last_structure_position[allele];
											last_structure_position[allele]++;
										}
										pair <string,int> k = make_pair(allele,start);
										pair <string,int> j = make_pair(allele,end);

										struct_gene_out << allele << "\t" << region << "\t" << convert_position[k] << "\t" << convert_position[j] << endl;
									}
								}

								struct_gene_out.close();



								// Mpileup
								ofstream samplot;
								samplot.open (outsamnew.c_str());
								for(auto value : samdata) {
									samplot << value << endl;
								}
								samplot.close();

								cmd = v_samtools + " sort -o " + outbamnew + " " + outsamnew;
								string out = GetStdoutFromCommand(cmd);
								cmd = v_samtools + " index " + outbamnew;
								out = GetStdoutFromCommand(cmd);
								removefile(outsamnew,v_debug);

								cmd = v_samtools + " mpileup -aa -Q 10 --excl-flags SECONDARY -o " + outpile + " -f " + outrefplot + " " + outbamnew;
								GetStdoutFromCommand(cmd);
								loadFasta(outrefplot);
								string covtext = processPileup(outpile, loadFasta(outrefplot), 10, 5);
								
								if ((v_full == 0) && (v_customize == 0))
								{
									string original_covtext = covtext;
									covtext = "";
									vector <string> lines;
									boost::split(lines,original_covtext,boost::is_any_of("\n"));
									int count = 0;
									int ignore = 0;
									for (auto line : lines)
									{
										if (line == "") {continue;}
										vector <string> data;
										boost::split(data,line,boost::is_any_of("\t"));
										char ch = data[2][0];

										if ((std::islower(ch)) || (data[1] == "N")){
											continue;
										}

										string allele = data[0];
										int pos = stoi(data[1]);
										string base = data[2];
										string covref = data[3];
										string covalt = data[4];

										pair <string,int> k = make_pair(allele,pos);

										if (convert_position.find(k) == convert_position.end()) {continue;}

										string subline = "";
										subline.append(allele + "\t");
										subline.append(to_string(convert_position[k]));										
										subline.append("\t" + base + "\t" + covref + "\t" + covalt);
										covtext.append(subline + "\n");
									}
								}
								
								ofstream covreport;
								covreport.open (covreportfile.c_str());
								covreport << covtext;
								covreport.close();
								removefile(outpile,v_debug);


								if ((v_full == 1) || (v_customize == 1)) {
									cmd = "Rscript " + Rsc + " " + covreportfile + " " + genestrout + " " + png + " " + sample + " " + gene + " 12 8";
								}
								if ((v_full == 0) && (v_customize == 0)){
									cmd = "Rscript " + Rsc + " " + covreportfile + " " + genestrout + " " + png + " " + sample + " " + gene + "  12 8 cds";
								}
								GetStdoutFromCommand(cmd);

							} //end foreach combination



						}



						sample_progress_count++;
						
						removefile(outcp,v_debug);
						removefile(vcfouttrim,v_debug);
						removefile(vcfouttrimtreated,v_debug);
						removefile(vcfouttrimtreatednorm,v_debug);
						removefile(phasetmp_valid,v_debug);

						removefile(phasetmp,v_debug);
						removefile(hapcutfrags,v_debug);
						removefile(hapcutout,v_debug);
						removefile(vcfhapout,v_debug);
						removefile(vcfhapoutchecked,v_debug);

						int progress = int((sample_progress_count / sample_count) * 100);
						v_message = " > Processing " + gene + " ... " + to_string(progress) + "%";
						screen_message (screen_size, 0, v_message, 0, v_quiet);
						mtx_genotype.unlock();
						
					
						return 1;
					})
			);

		} // end sample loop
		for(auto && result: results_sample){result.get();} // waiting for all threads
 
		debug_message("End of sample loop");
		

		
		string callsfile = "";
		if (v_cds == 1) {callsfile = v_output_adjusted + gene + "/" + gene + ".cds_calls.txt";}
		if (v_full == 1) {callsfile = v_output_adjusted + gene + "/" + gene + ".full_calls.txt";}
		if (v_customize == 1) {callsfile = v_output_adjusted + gene + "/" + gene + ".customized_calls.txt";}
		ofstream outcall;
		outcall.open (callsfile.c_str());

		if ((v_full == 1) || (v_customize == 1)) {
			outcall << "Sample\tGene\tCopy_number\tCall\tAggregated\tThree-field\tRatio\tMissmatches\tMissings\tObs\tNotes" << endl;
		}
		else {
			outcall << "Sample\tGene\tCopy_number\tCall\tThree-field\tRatio\tMissmatches\tMissings\tObs\tNotes" << endl;
		}

		for (auto item : filepaths)
		{
			string sample = item.first;
			
			map <string,string> best_results_ratio;
			map <string,string> best_results_error;
			map <string,string> best_results_miss;
			map <string,string> best_results_note;

			string reportfile = v_output_adjusted + gene + "/reports/" + sample + "." + gene + ".txt";
			ifstream file(reportfile.c_str());
			
			int last_dif = 1000;
			string cp = "";
			for( std::string line; getline( file, line ); )
			{
				if (line == "") {continue;}
				if (line.find("Allele_A") != std::string::npos) {continue;}
				vector <string> data;
				boost::split(data,line,boost::is_any_of("\t"));
				
				if (cp == "") {	cp = data[1]; }

				string call = data[3];
				if (data[4] != "NA") {call.append("+" + data[4]);}
				if (data[5] != "NA") {call.append("+" + data[5]);}
				if (data[6] != "NA") {call.append("+" + data[6]);}


				if (data[7] != "NA") {
					int test = stoi(data[7]);
					int valid = stoi(data[8]);
					int dif = test - valid;
					
					if (last_dif == 1000) {last_dif = dif;}
					if (dif != last_dif) {break;}
				}

				string ratio = data[12];
				string errors = data[9];
				string miss = data[11];
				string note = data[13];
				

				if (errors == "none") {errors = "";}
				if (miss == "none") {miss = "";}
				
				best_results_ratio[call] = ratio;
				best_results_error[call] = errors;
				best_results_miss[call] = miss;
				best_results_note[call] = note;

				if (data[11] == "NA") {
					best_results_ratio[call] = "NA";
					best_results_error[call] = "NA";
					best_results_miss[call] = "NA";
				}
				
			}
			file.close();
	
			int hits = 0;
			string call_line;
			string ratio_line;
			string error_line;
			string miss_line;
			
		
			map <string,int> note_list;
			for (auto item : best_results_ratio)
			{
				string call = item.first;
				string ratio = item.second;
				string error = best_results_error[call];
				vector <string> errors;
				if (error != "") {boost::split(errors,error,boost::is_any_of(";"));}

				string miss = best_results_miss[call];
				vector <string> missvec;
				if (miss != "") {boost::split(missvec,miss,boost::is_any_of(";"));}


				hits++;
				if (call_line != "") {call_line.append(";" + call);}
				if (call_line == "") {call_line = call;}

				if (ratio_line != "") {ratio_line.append(";" + ratio);}
				if (ratio_line == "") {ratio_line = ratio;}

				if (error_line != "") {error_line.append(";" + to_string(errors.size()));}
				if (error_line == "") {error_line = to_string(errors.size());}
				
				if (miss_line != "") {miss_line.append(";" + to_string(missvec.size()));}
				if (miss_line == "") {miss_line = to_string(missvec.size());}

				note_list[best_results_note[call]] = 1;

			}


			string notes = "";
			for (auto n : note_list) {
				if (n.first == "-") {continue;}

				notes.append(";" + n.first);
			}
			if (notes != "") {notes = notes.substr(1);}
			if (notes == "") {notes = "-";}


			string aggregate = "";
			if (v_full == 1) {aggregate = aggregateHLAAlleles(call_line);}
			if (v_customize == 1) {aggregate = aggregateHLAAlleles(call_line);}


			string threefield = "";
			if (((v_full == 1) || (v_customize == 1)) || (v_nanopore == 1))
			{
				
				auto reduceAllele = [](const std::string& allele) -> std::string {
						int colonCount = std::count(allele.begin(), allele.end(), ':');
						
						if (colonCount == 3) {
							std::string suffix = "";
							if (!allele.empty() && std::isalpha(allele.back())) {
								suffix = allele.back();
							}
							
							size_t pos = 0;
							int colonsSeen = 0;
							for (size_t i = 0; i < allele.length(); ++i) {
								if (allele[i] == ':') {
									colonsSeen++;
									if (colonsSeen == 3) {
										pos = i;
										break;
									}
								}
							}
							return allele.substr(0, pos) + suffix;
						}
						
						// For 2-field or 3-field alleles, return unchanged
						return allele;
					};
		


				std::vector<std::string> combinations;
				std::stringstream ss(call_line);
				std::string combination;

				while (std::getline(ss, combination, ';')) {
					combinations.push_back(combination);
				}

				vector<string> processedCombinations;

				for (const std::string& combo : combinations) {
					std::vector<std::string> alleles;
					std::stringstream comboStream(combo);
					std::string allele;
					
					while (std::getline(comboStream, allele, '+')) {
						alleles.push_back(reduceAllele(allele));
					}
					
					std::string processedCombo;
					for (size_t i = 0; i < alleles.size(); ++i) {
						if (i > 0) processedCombo += "+";
						processedCombo += alleles[i];
					}
					
					processedCombinations.push_back(processedCombo);
				}

				std::vector<std::string> uniqueCombinations;
				for (const std::string& combo : processedCombinations) {
					if (std::find(uniqueCombinations.begin(), uniqueCombinations.end(), combo) == uniqueCombinations.end()) {
						uniqueCombinations.push_back(combo);
					}
				}

				
				for (size_t i = 0; i < uniqueCombinations.size(); ++i) {
					threefield.append(uniqueCombinations[i]);
					if (i < uniqueCombinations.size() - 1) {
						threefield.append(";");
					}
				}

			}


				
				


			if (hits > 10)
			{
				string obs = "minimum mismatch: " + to_string(last_dif) + ", missings: " + miss_line + ", allele combinations: " + call_line;
				if ((v_full == 1) || (v_customize == 1)){
					outcall << sample << "\t" << gene << "\t" << cp << "\t" << "Unresolved -- too many options" << "\t" << aggregate << "\t" << threefield << "\t" << "NA" << "\t" << "NA" << "\t" << "NA" << "\t" << obs << "\t" << notes << endl;
				}
				else {
					outcall << sample << "\t" << gene << "\t" << cp << "\t" << "Unresolved -- too many options" << "\t" << threefield << "\t" << "NA" << "\t" << "NA" << "\t" << "NA" << "\t" << obs << "\t" << notes << endl;
				}
			}
			if (hits <= 10)
			{
				if ((v_full == 1) || (v_customize == 1)){
					outcall << sample << "\t" << gene << "\t" << cp << "\t" << call_line << "\t" << aggregate << "\t" << threefield << "\t" << ratio_line << "\t" << error_line << "\t" << miss_line << "\t" << "-" << "\t" << notes << endl;
				}
				else {
					outcall << sample << "\t" << gene << "\t" << cp << "\t" << call_line << "\t" << threefield << "\t" << ratio_line << "\t" << error_line << "\t" << miss_line << "\t" << "-" << "\t" << notes << endl;
				}
			}
		}
		
		outcall.close();
		
		
		removefile(bed_file,v_debug);
 		v_message = " > Processing " + gene + " ... done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		
	} // end loop genes
	

	
  
	auto files = getTxtFiles(v_output_adjusted);
	std::sort(files.begin(), files.end());
	string outputFile = v_output_adjusted + "/calls.txt";
	combineFiles(files, outputFile);

			
	v_message = "Analysis complete.";
	screen_message (screen_size, 0, v_message, 1, v_quiet);

}  // end function 
    