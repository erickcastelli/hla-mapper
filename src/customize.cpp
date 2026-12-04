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
#include <unordered_set>
#include <numeric>
#include <cmath>
#include <fstream>
#include <cstdlib>
#include <memory>
#include <climits>
#include <functional>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <sys/stat.h>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include "external.hpp"
#include "functions.hpp"
#include "ThreadPool.hpp"

namespace fs = filesystem;
using namespace std;


map <int,int> ignored_positions;


mutex mtx_motif;


struct GenomicRegion {
    std::string chromosome;
    int start;
    int end;
    
    GenomicRegion(const std::string& chr, int s, int e) 
        : chromosome(chr), start(s), end(e) {}
        
    std::string toString() const {
        return chromosome + ":" + std::to_string(start) + "-" + std::to_string(end);
    }
};

struct ExonSegment {
    int start;
    int end;
    std::vector<int> coverage;
    double mean_coverage;
    double cv;
    
    ExonSegment(int s, int e) : start(s), end(e), mean_coverage(0.0), cv(0.0) {}
};

struct RegionStats {
    double mean;
    double variance;
    double cv;
    double stability_score; 
    int valid_positions;
    
    RegionStats() : mean(0.0), variance(0.0), cv(0.0), stability_score(0.0), valid_positions(0) {}
};

class ExomeCoverageAnalyzer {
private:
    GenomicRegion parseCoordinate(const std::string& coordinate) {
        size_t colon_pos = coordinate.find(':');
        size_t dash_pos = coordinate.find('-');
        
        if (colon_pos == std::string::npos || dash_pos == std::string::npos) {
            throw std::invalid_argument("Invalid coordinate format. Expected chr:start-end");
        }
        
        std::string chr = coordinate.substr(0, colon_pos);
        int start = std::stoi(coordinate.substr(colon_pos + 1, dash_pos - colon_pos - 1));
        int end = std::stoi(coordinate.substr(dash_pos + 1));
        
        return GenomicRegion(chr, start, end);
    }
    
    std::string executeCommand(const std::string& command) {
        std::string result;
        std::unique_ptr<FILE, decltype(&pclose)> pipe(popen(command.c_str(), "r"), pclose);
        
        if (!pipe) {
            throw std::runtime_error("Failed to execute command: " + command);
        }
        
        char buffer[4096];
        while (fgets(buffer, sizeof(buffer), pipe.get()) != nullptr) {
            result += buffer;
        }
        
        return result;
    }
    

    std::vector<int> getCoverageData(const std::vector<std::string>& bam_files,
                                     const GenomicRegion& region, int N) {
        std::vector<int> combined_coverage(region.end - region.start + 1, 0);
        std::vector<int> position_counts(region.end - region.start + 1, 0);
        
        // Process N samples
        int samples_processed = std::min(N, static_cast<int>(bam_files.size()));
        
        if (v_debug == 1) {
            std::cout << "Processing " << samples_processed << " samples for region " 
                    << region.toString() << std::endl;
        }

        int loop = 0;
        for (auto item : bam_files) {
  

            std::stringstream cmd;
            cmd << v_samtools << " depth --excl-flags SECONDARY -J -r " << region.chromosome << ":" 
                << region.start << "-" << region.end << " \"" << item << "\"";
            
            if (v_debug == 1) {
                std::cout << "Executing: " << cmd.str() << std::endl;
            }

            try {
                std::string output = executeCommand(cmd.str());
                std::istringstream iss(output);
                std::string line;
                int lines_processed = 0;
                
                while (std::getline(iss, line)) {
                    if (line.empty()) continue;
                    
                    std::istringstream line_stream(line);
                    std::string chr;
                    int pos, depth;
                    
                    if (line_stream >> chr >> pos >> depth) {
                        int idx = pos - region.start;
                        if (idx >= 0 && idx < combined_coverage.size()) {
                            combined_coverage[idx] += depth;
                            position_counts[idx]++;
                            lines_processed++;
                        }
                    }
                }
                
                if (v_debug == 1) {
                    std::cout << "Sample " << loop+1 << ": processed " << lines_processed 
                            << " positions" << std::endl;
                }
                if (lines_processed > 0) {loop++;}

            } catch (const std::exception& e) {
                std::cerr << "Warning: Error processing " << item 
                          << ": " << e.what() << std::endl;
            }

            if (loop == samples_processed) {break;}
        }
        

        int positions_with_coverage = 0;
        for (size_t i = 0; i < combined_coverage.size(); i++) {
            if (position_counts[i] > 0) {
                combined_coverage[i] = combined_coverage[i] / samples_processed;
                if (combined_coverage[i] > 0) {
                    positions_with_coverage++;
                }
            } else {
                combined_coverage[i] = 0;
            }
        }
        
        if (v_debug == 1) {
        std::cout << "Total positions with coverage: " << positions_with_coverage 
                  << " out of " << combined_coverage.size() << std::endl;
        }

        return combined_coverage;
    }
    

    std::vector<ExonSegment> identifyExonSegments(const std::vector<int>& coverage,
                                                  int gene_start, int min_segment_length = 50) {
        std::vector<ExonSegment> segments;
        int segment_start = -1;
        
        for (size_t i = 0; i < coverage.size(); i++) {
            if (coverage[i] >= 5) {
                if (segment_start == -1) {
                    segment_start = i;
                }
            } else {
                if (segment_start != -1) {
                    int segment_length = i - segment_start;
                    if (segment_length >= min_segment_length) {
                        ExonSegment segment(gene_start + segment_start, gene_start + i - 1);
                        segment.coverage.assign(coverage.begin() + segment_start, 
                                              coverage.begin() + i);
                        segments.push_back(segment);
                    }
                    segment_start = -1;
                }
            }
        }
        
        // Handle case where segment extends to end
        if (segment_start != -1) {
            int segment_length = coverage.size() - segment_start;
            if (segment_length >= min_segment_length) {
                ExonSegment segment(gene_start + segment_start, gene_start + coverage.size() - 1);
                segment.coverage.assign(coverage.begin() + segment_start, coverage.end());
                segments.push_back(segment);
            }
        }
        
        return segments;
    }
    
    RegionStats calculateStats(const std::vector<int>& coverage, double reference_mean = 0.0) {
        RegionStats stats;
        
        // Only consider positions with coverage > 5
        std::vector<int> valid_coverage;
        for (int cov : coverage) {
            if (cov >= 5) {
                valid_coverage.push_back(cov);
            }
        }
        
        if (valid_coverage.empty()) {
            return stats;
        }
        
        stats.valid_positions = valid_coverage.size();
        

        double sum = std::accumulate(valid_coverage.begin(), valid_coverage.end(), 0.0);
        stats.mean = sum / valid_coverage.size();
        

        double sq_sum = 0.0;
        for (int cov : valid_coverage) {
            sq_sum += (cov - stats.mean) * (cov - stats.mean);
        }
        stats.variance = sq_sum / valid_coverage.size();
        

        if (stats.mean > 0) {
            stats.cv = std::sqrt(stats.variance) / stats.mean;
        }
        

        double mean_deviation = 0.0;
        if (reference_mean > 0) {
            mean_deviation = std::abs(stats.mean - reference_mean) / reference_mean;
        }
        

        double coverage_penalty = 0.0;
        if (stats.mean < 20) {  // Adjust threshold as needed
            coverage_penalty = (20 - stats.mean) / 20.0;
        }

        stats.stability_score = stats.cv + (0.5 * mean_deviation) + coverage_penalty;
        
        return stats;
    }
    
    GenomicRegion findBestRegionInSegment(const ExonSegment& segment, int Y, 
                                          const std::vector<int>& full_coverage, 
                                          int gene_start) {
        if (v_debug == 1) {
        std::cout << "Searching segment " << segment.start << "-" << segment.end 
                  << " (length=" << segment.coverage.size() << ") for region of size " << Y << std::endl;
        }

        if (segment.coverage.size() < Y) {
            if (v_debug == 1) {
                std::cout << "Segment too small for requested size Y=" << Y << std::endl;
            }
            return GenomicRegion("", -1, -1);
        }
        
        GenomicRegion best_region("", -1, -1);
        double best_stability = std::numeric_limits<double>::max();
        int valid_windows = 0;
        
        for (size_t i = 0; i <= segment.coverage.size() - Y; i++) {
            int window_start = segment.start + i;
            int window_end = window_start + Y - 1;
            
            for (int a = window_start; a <= window_end; a++)
            {
					if (ignored_positions.find(a) != ignored_positions.end()) {continue;}           
            }
            
            int start_idx = window_start - gene_start;
            int end_idx = window_end - gene_start;
            
            if (start_idx < 0 || end_idx >= full_coverage.size()) {
                continue;
            }
            
            std::vector<int> window_coverage(full_coverage.begin() + start_idx,
                                           full_coverage.begin() + end_idx + 1);
            

            bool all_covered = true;
            int min_coverage = INT_MAX;
            int max_coverage = 0;
            double sum_coverage = 0;
            
            for (int cov : window_coverage) {
                if (cov < 5) {
                    all_covered = false;
                    break;
                }
                min_coverage = std::min(min_coverage, cov);
                max_coverage = std::max(max_coverage, cov);
                sum_coverage += cov;
            }
            
            if (!all_covered) {
                continue;
            }
            
            valid_windows++;
            double mean_cov = sum_coverage / window_coverage.size();
            
            if (v_debug == 1) {
                std::cout << "Valid window at " << window_start << "-" << window_end 
                        << ": min=" << min_coverage << ", max=" << max_coverage 
                        << ", mean=" << mean_cov << std::endl;
            }    
            RegionStats window_stats = calculateStats(window_coverage, segment.mean_coverage);
            
            if (window_stats.valid_positions == Y && window_stats.stability_score < best_stability) {
                best_stability = window_stats.stability_score;
                best_region.start = window_start;
                best_region.end = window_end;
                if (v_debug == 1) {
                    std::cout << "New best window: " << window_start << "-" << window_end 
                          << " (stability=" << best_stability << ")" << std::endl;
                }
            }
        }
        if (v_debug == 1) {
            std::cout << "Found " << valid_windows << " valid windows in segment" << std::endl;
        }
        return best_region;
    }

struct CandidateRegion {
    GenomicRegion region;
    double stability_score;
};



public:
std::string findBestExomeCoverageRegion(const std::vector<std::string>& bam_files,
                                            const std::string& gene_coordinate,
                                            int N, int Y, int num_candidates = 1) {
        if (bam_files.empty()) {
            throw std::invalid_argument("No BAM files provided");
        }
        
        if (N <= 0 || N > bam_files.size()) {
            throw std::invalid_argument("Invalid N: must be between 1 and number of BAM files");
        }
        
        GenomicRegion gene_region = parseCoordinate(gene_coordinate);
        
        if (Y <= 0) {
            throw std::invalid_argument("Invalid Y: must be positive");
        }
        
        std::vector<int> coverage = getCoverageData(bam_files, gene_region, N);
        std::vector<ExonSegment> segments = identifyExonSegments(coverage, gene_region.start);
        
        if (segments.empty()) {
            return "";
            throw std::runtime_error("No exon segments found with sufficient coverage");
        }
        
        if (v_debug == 1) {
            std::cout << "Found " << segments.size() << " exon segments" << std::endl;
        }

        for (auto& segment : segments) {
            RegionStats segment_stats = calculateStats(segment.coverage);
            segment.mean_coverage = segment_stats.mean;
            segment.cv = segment_stats.cv;
            
            if (v_debug == 1) {
                std::cout << "Segment " << segment.start << "-" << segment.end 
                        << ": mean=" << segment.mean_coverage 
                        << ", CV=" << segment.cv << std::endl;
            }
        }
        
        std::vector<CandidateRegion> all_candidates;
        
        for (const auto& segment : segments) {
            if (segment.coverage.size() < static_cast<size_t>(Y)) {
                continue;
            }
            
            for (size_t i = 0; i <= segment.coverage.size() - Y; i++) {
                int window_start = segment.start + i;
                int window_end = window_start + Y - 1;
                
                bool has_ignored = false;
                for (int a = window_start; a <= window_end; a++) {
                    if (ignored_positions.find(a) != ignored_positions.end()) {
                        has_ignored = true;
                        break;
                    }           
                }
                if (has_ignored) continue;
                
                int start_idx = window_start - gene_region.start;
                int end_idx = window_end - gene_region.start;
                
                if (start_idx < 0 || end_idx >= static_cast<int>(coverage.size())) {
                    continue;
                }
                
                std::vector<int> window_coverage(coverage.begin() + start_idx,
                                                 coverage.begin() + end_idx + 1);
                
                bool all_covered = true;
                for (int cov : window_coverage) {
                    if (cov < 5) {
                        all_covered = false;
                        break;
                    }
                }
                
                if (!all_covered) continue;
                
                RegionStats window_stats = calculateStats(window_coverage, segment.mean_coverage);
                
                if (window_stats.valid_positions == Y) {
                    GenomicRegion reg(gene_region.chromosome, window_start, window_end);
                    all_candidates.push_back({reg, window_stats.stability_score});
                }
            }
        }
        
        if (all_candidates.empty()) {
            throw std::runtime_error("No suitable region found with complete coverage of size " + std::to_string(Y));
        }
        
        std::sort(all_candidates.begin(), all_candidates.end(), [](const CandidateRegion& a, const CandidateRegion& b) {
            return a.stability_score < b.stability_score;
        });
        
        std::vector<GenomicRegion> selected_regions;
        
        for (const auto& cand : all_candidates) {
            if (selected_regions.size() >= static_cast<size_t>(num_candidates)) {
                break;
            }
            
            bool overlaps = false;
            for (const auto& sel : selected_regions) {
                if (cand.region.start <= sel.end && sel.start <= cand.region.end) {
                    overlaps = true;
                    break;
                }
            }
            
            if (!overlaps) {
                selected_regions.push_back(cand.region);
                if (v_debug == 1) {
                    std::cout << "Selected region: " << cand.region.toString() 
                              << " (stability=" << cand.stability_score << ")" << std::endl;
                }
            }
        }
        
        std::string result = "";
        for (size_t i = 0; i < selected_regions.size(); ++i) {
            if (i > 0) result += ","; // Separate regions by a comma
            result += selected_regions[i].toString();
        }
        
        return result;
    }
};


std::string findBestExomeCoverageRegion(const std::vector<std::string>& bam_files,
                                        const std::string& gene_coordinate,
                                        int N, int Y, int num_candidates = 1) {
    ExomeCoverageAnalyzer analyzer;
    return analyzer.findBestExomeCoverageRegion(bam_files, gene_coordinate, N, Y, num_candidates);
}



struct FragmentWithInterval {
    std::string sequence;
    std::string chr;
    int start; 
    int end;
};

struct BedInterval {
    std::string chr;
    int start;
    int end;
};

struct CigarOp {
    char op;
    int length;
};

struct SamAlignment {
    std::string qname;      // Query name
    int flag;                // Bitwise flag
    std::string rname;       // Reference name
    int pos;                 // 1-based position (will convert to 0-based)
    int mapq;                // Mapping quality
    std::vector<CigarOp> cigar;  // CIGAR operations
    std::string rnext;       // Ref name of mate
    int pnext;               // Position of mate
    int tlen;                // Template length
    std::string seq;         // Sequence
    std::string qual;        // Quality
    std::map<std::string, std::string> tags;  // Optional tags
};


std::vector<BedInterval> parseBedFile(const std::string& bed_file) {
    std::vector<BedInterval> intervals;
    std::ifstream bed(bed_file);
    std::string line;
    
    while (std::getline(bed, line)) {
        if (line.empty() || line[0] == '#') continue;
        
        std::istringstream iss(line);
        BedInterval interval;
        iss >> interval.chr >> interval.start >> interval.end;
        intervals.push_back(interval);
    }
    
    return intervals;
}

std::vector<CigarOp> parseCigar(const std::string& cigar_str) {
    std::vector<CigarOp> cigar;
    if (cigar_str == "*") return cigar;
    
    int num = 0;
    for (char c : cigar_str) {
        if (std::isdigit(c)) {
            num = num * 10 + (c - '0');
        } else {
            cigar.push_back({c, num});
            num = 0;
        }
    }
    
    return cigar;
}

SamAlignment parseSamLine(const std::string& line) {
    SamAlignment aln;
    std::istringstream iss(line);
    std::string cigar_str;
    
    iss >> aln.qname >> aln.flag >> aln.rname >> aln.pos >> aln.mapq 
        >> cigar_str >> aln.rnext >> aln.pnext >> aln.tlen >> aln.seq >> aln.qual;
    
    if (aln.pos > 0) aln.pos--;
    
    aln.cigar = parseCigar(cigar_str);
    
    std::string tag;
    while (iss >> tag) {
        size_t colon1 = tag.find(':');
        size_t colon2 = tag.find(':', colon1 + 1);
        if (colon1 != std::string::npos && colon2 != std::string::npos && colon1 == 2) {
            std::string tag_name = tag.substr(0, colon1);
            std::string tag_type = tag.substr(colon1 + 1, 1);
            std::string tag_value = tag.substr(colon2 + 1);
            aln.tags[tag_name] = tag_value;
        }
    }
    
    static int debug_count = 0;
    if (debug_count < 5 && aln.tags.find("RG") != aln.tags.end()) {
        debug_count++;
    }
    
    return aln;
}


int calculateRefEnd(int ref_start, const std::vector<CigarOp>& cigar) {
    int ref_pos = ref_start;
    
    for (const auto& op : cigar) {
        switch (op.op) {
            case 'M':  // Match/mismatch
            case '=':  // Match
            case 'X':  // Mismatch
            case 'D':  // Deletion
            case 'N':  // Skipped region
                ref_pos += op.length;
                break;
            case 'I':  // Insertion
            case 'S':  // Soft clipping
            case 'H':  // Hard clipping
            case 'P':  // Padding
                break;
        }
    }
    
    return ref_pos;
}


std::vector<FragmentWithInterval> extractFragmentsWithIntervals(const SamAlignment& aln, const std::vector<BedInterval>& intervals) {
    std::vector<FragmentWithInterval> fragments;
    
    if (aln.flag & 0x4) return fragments;
    if (aln.rname == "*") return fragments;
    
    int ref_start = aln.pos;  // Already 0-based
    int ref_end = calculateRefEnd(ref_start, aln.cigar);
    
    for (const auto& interval : intervals) {
        if (interval.chr != aln.rname) continue;
        
        if (ref_end <= interval.start || ref_start >= interval.end) continue;
        
        int read_pos = 0;
        int ref_pos = ref_start;
        std::vector<std::pair<int, int>> read_fragments;  // (start, end) in read coordinates
        
        int frag_start = -1;
        bool in_interval = false;
        
        for (const auto& op : aln.cigar) {
            switch (op.op) {
                case 'M':  // Match/mismatch
                case '=':  // Match
                case 'X':  // Mismatch
                    for (int i = 0; i < op.length; i++) {
                        if (ref_pos >= interval.start && ref_pos < interval.end) {
                            if (!in_interval) {
                                frag_start = read_pos;
                                in_interval = true;
                            }
                        } else {
                            if (in_interval) {
                                read_fragments.push_back({frag_start, read_pos});
                                in_interval = false;
                            }
                        }
                        read_pos++;
                        ref_pos++;
                    }
                    break;
                    
                case 'I':  // Insertion
                case 'S':  // Soft clipping
                    // These consume query but not reference
                    if (in_interval) {
                        // Include insertions if we're in the interval
                        read_pos += op.length;
                    } else {
                        read_pos += op.length;
                    }
                    break;
                    
                case 'D':  // Deletion
                case 'N':  // Skipped region
                    // These consume reference but not query
                    for (int i = 0; i < op.length; i++) {
                        if (ref_pos >= interval.start && ref_pos < interval.end) {
                            if (!in_interval) {
                                frag_start = read_pos;
                                in_interval = true;
                            }
                        } else {
                            if (in_interval) {
                                read_fragments.push_back({frag_start, read_pos});
                                in_interval = false;
                            }
                        }
                        ref_pos++;
                    }
                    break;
                    
                case 'H':  // Hard clipping
                case 'P':  // Padding
                    // These don't consume anything
                    break;
            }
        }
        
        if (in_interval && frag_start >= 0) {
            read_fragments.push_back({frag_start, read_pos});
        }
        
        for (const auto& frag : read_fragments) {
            if (frag.first < frag.second && frag.second <= (int)aln.seq.length()) {
                std::string fragment_seq = aln.seq.substr(frag.first, frag.second - frag.first);
                FragmentWithInterval frag_with_interval;
                frag_with_interval.sequence = fragment_seq;
                frag_with_interval.chr = interval.chr;
                frag_with_interval.start = interval.start;
                frag_with_interval.end = interval.end;
                fragments.push_back(frag_with_interval);
            }
        }
    }
    
    return fragments;
}


std::map<std::string, std::string> parseHeaderForSamples(const std::vector<std::string>& header_lines) {
    std::map<std::string, std::string> rg_to_sample;
    
    for (const auto& line : header_lines) {
        if (line.substr(0, 3) == "@RG") {
            std::string rg_id, sample_name;
            
            // Find ID: and SM: tags in the header line
            size_t id_pos = line.find("ID:");
            if (id_pos != std::string::npos) {
                size_t id_start = id_pos + 3;
                size_t id_end = line.find_first_of("\t ", id_start);
                if (id_end == std::string::npos) id_end = line.length();
                rg_id = line.substr(id_start, id_end - id_start);
            }
            
            size_t sm_pos = line.find("SM:");
            if (sm_pos != std::string::npos) {
                size_t sm_start = sm_pos + 3;
                size_t sm_end = line.find_first_of("\t ", sm_start);
                if (sm_end == std::string::npos) sm_end = line.length();
                sample_name = line.substr(sm_start, sm_end - sm_start);
            }
            
            if (!rg_id.empty() && !sample_name.empty()) {
                rg_to_sample[rg_id] = sample_name;
                std::cerr << "Found RG->Sample mapping: " << rg_id << " -> " << sample_name << std::endl;
            }
        }
    }
    
    return rg_to_sample;
}

void extractFragmentsFromSAM(const std::string& sam_file, 
                             const std::string& bed_file,
                             const std::string& output_fasta) {
    
    std::vector<BedInterval> intervals = parseBedFile(bed_file);
    if (intervals.empty()) {
        return;
    }
    
    std::ifstream sam(sam_file);
    if (!sam) {
        return;
    }
    
    std::vector<std::string> header_lines;
    std::string line;
    
    while (std::getline(sam, line)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            header_lines.push_back(line);
        } else {
            break;
        }
    }
    
    std::map<std::string, std::string> rg_to_sample = parseHeaderForSamples(header_lines);
    
    std::map<std::string, std::set<std::string>> sample_fragment_keys;
    std::map<std::string, std::vector<FragmentWithInterval>> sample_fragments;
    
    if (!line.empty() && line[0] != '@') {
        SamAlignment aln = parseSamLine(line);
        
        std::string sample_name = "unknown";
        if (aln.tags.find("RG") != aln.tags.end()) {
            std::string rg_id = aln.tags["RG"];
            if (rg_to_sample.find(rg_id) != rg_to_sample.end()) {
                sample_name = rg_to_sample[rg_id];
            } else {
                sample_name = rg_id;
            }
        }
        
        std::vector<FragmentWithInterval> fragments = extractFragmentsWithIntervals(aln, intervals);
        for (const auto& frag : fragments) {
            std::string unique_key = frag.sequence + "|" + frag.chr + ":" + 
                                   std::to_string(frag.start) + "-" + std::to_string(frag.end);
            
            if (sample_fragment_keys[sample_name].find(unique_key) == sample_fragment_keys[sample_name].end()) {
                sample_fragment_keys[sample_name].insert(unique_key);
                sample_fragments[sample_name].push_back(frag);
            }
        }
    }
    
    int line_count = 0;
    while (std::getline(sam, line)) {
        if (line.empty() || line[0] == '@') continue;
        
        line_count++;
        
        SamAlignment aln = parseSamLine(line);
        
        std::string sample_name = "unknown";
        if (aln.tags.find("RG") != aln.tags.end()) {
            std::string rg_id = aln.tags["RG"];
            if (rg_to_sample.find(rg_id) != rg_to_sample.end()) {
                sample_name = rg_to_sample[rg_id];
            } else {
                sample_name = rg_id;
            }
        }
        
        std::vector<FragmentWithInterval> fragments = extractFragmentsWithIntervals(aln, intervals);
        for (const auto& frag : fragments) {
            std::string unique_key = frag.sequence + "|" + frag.chr + ":" + 
                                   std::to_string(frag.start) + "-" + std::to_string(frag.end);
            
            if (sample_fragment_keys[sample_name].find(unique_key) == sample_fragment_keys[sample_name].end()) {
                sample_fragment_keys[sample_name].insert(unique_key);
                sample_fragments[sample_name].push_back(frag);
            }
        }
    }
    
    sam.close();
    
    std::ofstream out(output_fasta);
    if (!out) {
        std::cerr << "Failed to open output file: " << output_fasta << std::endl;
        return;
    }
    
    for (const auto& sample_pair : sample_fragments) {
        int seq_counter = 1;
        for (const auto& frag : sample_pair.second) {
            out << ">" << sample_pair.first << "_fragment_" << seq_counter++ 
                << "_len_" << frag.sequence.length() 
                << ";start:" << frag.start 
                << ";end:" << frag.end << "\n";
            out << frag.sequence << "\n";
        }
    }
    
    out.close();
}



void processMultiSampleSAM(std::istream& sam_input,
                          const std::vector<BedInterval>& intervals,
                          std::ostream& fasta_output) {
    
    std::vector<std::string> header_lines;
    std::string line;
    
    while (std::getline(sam_input, line)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            header_lines.push_back(line);
        } else {
            break;
        }
    }
    
    std::map<std::string, std::string> rg_to_sample = parseHeaderForSamples(header_lines);
    
    std::map<std::string, std::set<std::string>> sample_fragment_keys;
    std::map<std::string, std::vector<FragmentWithInterval>> sample_fragments;
    
    if (!line.empty() && line[0] != '@') {
        SamAlignment aln = parseSamLine(line);
        
        std::string sample_name = "unknown";
        if (aln.tags.find("RG") != aln.tags.end()) {
            std::string rg_id = aln.tags["RG"];
            if (rg_to_sample.find(rg_id) != rg_to_sample.end()) {
                sample_name = rg_to_sample[rg_id];
            } else {
                sample_name = rg_id;
            }
        }
        
        std::vector<FragmentWithInterval> fragments = extractFragmentsWithIntervals(aln, intervals);
        for (const auto& frag : fragments) {
            std::string unique_key = frag.sequence + "|" + frag.chr + ":" + 
                                   std::to_string(frag.start) + "-" + std::to_string(frag.end);
            
            if (sample_fragment_keys[sample_name].find(unique_key) == sample_fragment_keys[sample_name].end()) {
                sample_fragment_keys[sample_name].insert(unique_key);
                sample_fragments[sample_name].push_back(frag);
            }
        }
    }
    
    while (std::getline(sam_input, line)) {
        if (line.empty() || line[0] == '@') continue;
        
        SamAlignment aln = parseSamLine(line);
        
        std::string sample_name = "unknown";
        if (aln.tags.find("RG") != aln.tags.end()) {
            std::string rg_id = aln.tags["RG"];
            if (rg_to_sample.find(rg_id) != rg_to_sample.end()) {
                sample_name = rg_to_sample[rg_id];
            } else {
                sample_name = rg_id;
            }
        }
        
        std::vector<FragmentWithInterval> fragments = extractFragmentsWithIntervals(aln, intervals);
        for (const auto& frag : fragments) {
            std::string unique_key = frag.sequence + "|" + frag.chr + ":" + 
                                   std::to_string(frag.start) + "-" + std::to_string(frag.end);
            
            if (sample_fragment_keys[sample_name].find(unique_key) == sample_fragment_keys[sample_name].end()) {
                sample_fragment_keys[sample_name].insert(unique_key);
                sample_fragments[sample_name].push_back(frag);
            }
        }
    }
    
    for (const auto& sample_pair : sample_fragments) {
        int seq_counter = 1;
        for (const auto& frag : sample_pair.second) {
            fasta_output << ">" << sample_pair.first << "_fragment_" << seq_counter++ 
                        << "_len_" << frag.sequence.length()
                        << ";start:" << frag.start 
                        << ";end:" << frag.end << "\n";
            fasta_output << frag.sequence << "\n";
        }
    }
}






string IdenticalAlleles(string fas)
{
    if (! fileExists(fas)) { return "error";}

    map <int,int> start_positions;
    map <string,int> alleles;
    map <pair<string,int>,string> infoseq;
    
    ifstream fasta(fas.c_str());
    string id = "";
    for( std::string line; getline( fasta, line ); )
    {
        if (line == "") {continue;}
        if (line.substr(0,1) == ">") {
            vector <string> data;
            boost::split(data,line,boost::is_any_of("_"));
            string allele = data[1];
            boost::split(data,line,boost::is_any_of(";"));
            string start_str = data[1];
            string end_str = data[2];
            boost::split(data,start_str,boost::is_any_of(":"));
            int start = stoi(data[1]);
            boost::split(data,end_str,boost::is_any_of(":"));
            int end = stoi(data[1]);

            getline( fasta, line );
            string seq = line;

            start_positions[start] = 1;
            alleles[allele] = 1;

            pair <string,int> k;
            k = make_pair(allele,start);
            
            if (infoseq.find(k) == infoseq.end()) { infoseq[k] = seq; continue;}
            if (infoseq.find(k) != infoseq.end()) { infoseq[k].append("\n" + seq); continue;}
        }
    }
    fasta.close();


    map <string,int> used;
    map <string,string> identicals;
    for (auto allele1 : alleles)
    {
        string alleleA = allele1.first;
        if (used.find(alleleA) != used.end()){continue;}

        for (auto allele2: alleles)
        {
            string alleleB = allele2.first;
            if (alleleB == alleleA) {continue;}
            if (used.find(alleleB) != used.end()){continue;}


            int valid = 0;
            int tested = 0;
            for (auto pos : start_positions)
            {
                int position = pos.first;

                pair <string,int> k1 = make_pair(alleleA,position);;
                pair <string,int> k2 = make_pair(alleleB,position);;
                
                if (infoseq.find(k1) == infoseq.end()) {continue;}
                if (infoseq.find(k2) == infoseq.end()) {continue;}


                vector <string> seqAvec;
                boost::split(seqAvec,infoseq[k1],boost::is_any_of("\n"));

                vector <string> seqBvec;
                boost::split(seqBvec,infoseq[k2],boost::is_any_of("\n"));


                if ((seqAvec.size() == 1) && (seqBvec.size() == 1))
                {

                    tested++;

                    string seqA = infoseq[k1];
                    string seqB = infoseq[k2];

                    if (seqA == seqB) {valid++; continue;}
                    if (seqA.find(seqB) != std::string::npos) {valid++; continue;}
                    if (seqB.find(seqA) != std::string::npos) {valid++; continue;}
                }

                if ((seqAvec.size() == 1) && (seqBvec.size() > 1))
                {
                    
                    string seqA = infoseq[k1];
                    for (auto seq : seqBvec)
                    {
                        if (seq == "") {continue;}
                        tested++;
                        if (seqA == seq) {valid++; continue;}
                        if (seqA.find(seq) != std::string::npos) {valid++; continue;}
                        if (seq.find(seqA) != std::string::npos) {valid++; continue;}
                    }
                }


                if ((seqAvec.size() > 1) && (seqBvec.size() == 1))
                {
                    
                    string seqB = infoseq[k2];
                    for (auto seq : seqAvec)
                    {
                        if (seq == "") {continue;}
                        tested++;
                        if (seqB == seq) {valid++; continue;}
                        if (seqB.find(seq) != std::string::npos) {valid++; continue;}
                        if (seq.find(seqB) != std::string::npos) {valid++; continue;}
                    }
                }


                if ((seqAvec.size() > 1) && (seqBvec.size() > 1))
                {
                    for (auto sA : seqAvec)
                    {
                        if (sA == "") {continue;}
                        tested++;

                        for (auto sB : seqBvec)
                        {
                            if (sA.find(sB) != std::string::npos) {valid++; continue;}
                            if (sB.find(sA) != std::string::npos) {valid++; continue;}
                        }
                    }
                }


            }

            if ((valid == tested) && (tested > 0)) {
                identicals[alleleA].append(";" + alleleB);
                used[alleleA] = 1;
                used[alleleB] = 1;
            }
        }
    }

    string res = "";
    for (auto item : identicals)
    {
        res.append(item.first);
        res.append(item.second);
        res.append("\n");
    }

    return res;

}



string IdenticalAllelesCores(string fas)
{
    if (! fileExists(fas)) { return "error";}

    map <int,int> start_positions;
    map <string,int> alleles;
    map <pair<string,int>,string> infoseq;
    
    ifstream fasta(fas.c_str());
    string id = "";
    for( std::string line; getline( fasta, line ); )
    {
        if (line == "") {continue;}
        if (line.substr(0,1) == ">") {
            vector <string> data;
            boost::split(data,line,boost::is_any_of("_"));
            string allele = data[1];
            boost::split(data,line,boost::is_any_of(";"));
            string start_str = data[1];
            string end_str = data[2];
            boost::split(data,start_str,boost::is_any_of(":"));
            int start = stoi(data[1]);
            boost::split(data,end_str,boost::is_any_of(":"));
            int end = stoi(data[1]);

            getline( fasta, line );
            string seq = line;

            start_positions[start] = 1;
            alleles[allele] = 1;

            pair <string,int> k;
            k = make_pair(allele,start);
            
            if (infoseq.find(k) == infoseq.end()) { infoseq[k] = seq; continue;}
            if (infoseq.find(k) != infoseq.end()) { infoseq[k].append("\n" + seq); continue;}
        }
    }
    fasta.close();


    map <string,string> uf_parent;
    for (auto &a : alleles) { uf_parent[a.first] = a.first; }

    std::function<string(const string&)> find_root = [&](const string &x) -> string
    {
        string root = x;
        while (uf_parent[root] != root) { root = uf_parent[root]; }
        string cur = x;
        while (uf_parent[cur] != root)
        {
            string next = uf_parent[cur];
            uf_parent[cur] = root; // path compression
            cur = next;
        }
        return root;
    };


    auto union_sets = [&](const string &a, const string &b)
    {
        string ra = find_root(a);
        string rb = find_root(b);
        if (ra != rb) { uf_parent[rb] = ra; }
    };

    vector<string> allele_list;
    for (auto &a : alleles) { allele_list.push_back(a.first); }

    vector< pair<string,string> > candidate_pairs;
    for (size_t i = 0; i < allele_list.size(); i++)
    {
        vector <string> groupingA;
        boost::split(groupingA,allele_list[i],boost::is_any_of(":"));
        string groupA = groupingA[0];

        for (size_t j = i + 1; j < allele_list.size(); j++)
        {
            vector <string> groupingB;
            boost::split(groupingB,allele_list[j],boost::is_any_of(":"));
            string groupB = groupingB[0];

            if (groupA != groupB) {continue;}

            candidate_pairs.push_back(make_pair(allele_list[i], allele_list[j]));
        }
    }

    int max = (stoi(v_threads) / 2) - 1;
    if (max < 1) {max = 1;}
    ThreadPool pool_core(max);
    std::vector< std::future<int> > results_core;

    vector< pair<string,string> > identical_pairs;

    for (auto &pr : candidate_pairs)
    {
        string alleleA = pr.first;
        string alleleB = pr.second;

        results_core.emplace_back(
        pool_core.enqueue([alleleA,alleleB,&identical_pairs,&start_positions,&infoseq]
        {

                int valid = 0;
                int tested = 0;
                for (auto pos : start_positions)
                {
                    int position = pos.first;

                    pair <string,int> k1 = make_pair(alleleA,position);;
                    pair <string,int> k2 = make_pair(alleleB,position);;
                    
                    if (infoseq.find(k1) == infoseq.end()) {continue;}
                    if (infoseq.find(k2) == infoseq.end()) {continue;}


                    vector <string> seqAvec;
                    boost::split(seqAvec,infoseq.at(k1),boost::is_any_of("\n"));

                    vector <string> seqBvec;
                    boost::split(seqBvec,infoseq.at(k2),boost::is_any_of("\n"));


                    if ((seqAvec.size() == 1) && (seqBvec.size() == 1))
                    {

                        tested++;

                        string seqA = infoseq.at(k1);
                        string seqB = infoseq.at(k2);

                        if (seqA == seqB) {valid++; continue;}
                        if (seqA.find(seqB) != std::string::npos) {valid++; continue;}
                        if (seqB.find(seqA) != std::string::npos) {valid++; continue;}
                    }

                    if ((seqAvec.size() == 1) && (seqBvec.size() > 1))
                    {
                        
                        string seqA = infoseq.at(k1);
                        for (auto seq : seqBvec)
                        {
                            if (seq == "") {continue;}
                            tested++;
                            if (seqA == seq) {valid++; continue;}
                            if (seq.size() < 10) {continue;}
                            if (seqA.size() < 10) {continue;}
                            if (seqA.find(seq) != std::string::npos) {valid++; continue;}
                            if (seq.find(seqA) != std::string::npos) {valid++; continue;}
                        }
                    }


                    if ((seqAvec.size() > 1) && (seqBvec.size() == 1))
                    {
                        
                        string seqB = infoseq.at(k2);
                        for (auto seq : seqAvec)
                        {
                            if (seq == "") {continue;}
                            tested++;
                            if (seqB == seq) {valid++; continue;}
                            if (seq.size() < 10) {continue;}
                            if (seqB.size() < 10) {continue;}
                            if (seqB.find(seq) != std::string::npos) {valid++; continue;}
                            if (seq.find(seqB) != std::string::npos) {valid++; continue;}
                        }
                    }


                    if ((seqAvec.size() > 1) && (seqBvec.size() > 1))
                    {
                        for (auto sA : seqAvec)
                        {
                            if (sA == "") {continue;}
                            if (sA.size() < 10) {continue;}
                            tested++;

                            for (auto sB : seqBvec)
                            {
                                if (sB.size() < 10) {continue;}
                                if (sA.find(sB) != std::string::npos) {valid++; continue;}
                                if (sB.find(sA) != std::string::npos) {valid++; continue;}
                            }
                        }
                    }


                }

                if ((valid == tested) && (tested > 0)) {
                    mtx_motif.lock();
                    identical_pairs.push_back(make_pair(alleleA, alleleB));
                    mtx_motif.unlock();
                }

                return 1;
	})
	);
    }

    for(auto && result: results_core){result.get();} // waiting for all threads

    for (auto &pr : identical_pairs)
    {
        union_sets(pr.first, pr.second);
    }

    map <string, vector<string> > groups;
    for (auto &a : allele_list)
    {
        string root = find_root(a);
        groups[root].push_back(a);
    }

    string res = "";
    for (auto &g : groups)
    {
        if (g.second.size() < 2) {continue;} // singletons have no indistinguishable partner

        vector<string> members = g.second;
        sort(members.begin(), members.end());

        res.append(members[0]);
        for (size_t i = 1; i < members.size(); i++)
        {
            res.append(";" + members[i]);
        }
        res.append("\n");
    }

    return res;

}






string IdenticalAllelesCores2(string fas)
{
    if (! fileExists(fas)) { return "error";}

    map <int,int> start_positions;
    map <string,int> alleles;
    map <pair<string,int>,string> infoseq;
    
    ifstream fasta(fas.c_str());
    string id = "";
    for( std::string line; getline( fasta, line ); )
    {
        if (line == "") {continue;}
        if (line.substr(0,1) == ">") {
            vector <string> data;
            boost::split(data,line,boost::is_any_of("_"));
            string allele = data[1];
            boost::split(data,line,boost::is_any_of(";"));
            string start_str = data[1];
            string end_str = data[2];
            boost::split(data,start_str,boost::is_any_of(":"));
            int start = stoi(data[1]);
            boost::split(data,end_str,boost::is_any_of(":"));
            int end = stoi(data[1]);

            getline( fasta, line );
            string seq = line;

            start_positions[start] = 1;
            alleles[allele] = 1;

            pair <string,int> k;
            k = make_pair(allele,start);
            
            if (infoseq.find(k) == infoseq.end()) { infoseq[k] = seq; continue;}
            if (infoseq.find(k) != infoseq.end()) { infoseq[k].append("\n" + seq); continue;}
        }
    }
    fasta.close();


    map <string,int> used;
    map <string,string> groups;




    for (auto item : alleles) {
        string alleleA = item.first;
        if (used.find(alleleA) != used.end()) {continue;}

        map <int,string> ref;
        for (auto pos : start_positions)
        {
            pair <string,int> k = make_pair(alleleA,pos.first);
            if (infoseq.find(k) != infoseq.end()) {ref[pos.first] = infoseq[k];}
            else {ref[pos.first] = "";}
        }

        ThreadPool pool_identical_sequences((stoi(v_threads) / 2));
        std::vector< std::future<int> > results_identical_sequences;

        for (auto item2 : alleles)
        {
            string alleleB = item2.first;           
            if (used.find(alleleB) != used.end()) {continue;}
            if (alleleB == alleleA) {continue;}
            
        
            results_identical_sequences.emplace_back(
                    pool_identical_sequences.enqueue([alleleA,alleleB,&used,start_positions,&infoseq,&groups,&ref]
                    {
                        int tested = 0;
                        int similar = 0;
                        
                        for (auto pos : start_positions)
                        {
                            int start = pos.first;

                            string seqA = ref[start];
                            if (seqA == "") {continue;}
                            string seqB = "";
                            pair <string,int> j = make_pair(alleleB,start);
                            if (infoseq.find(j) != infoseq.end()) {seqB = infoseq[j];}

                            if (seqB == "") {continue;}
                            tested++;

                            if (seqA == seqB) {similar++; continue;}
                            if (seqA.find(seqB) != std::string::npos) {similar++; continue;}
                            if (seqB.find(seqA) != std::string::npos) {similar++; continue;}
                        }

                        if (tested == similar) {
                            mtx_motif.lock();
                            groups[alleleA].append(";" + alleleB); 
                            used[alleleB] = 1;
                            mtx_motif.unlock();
                        }
                        return 1;
                    })
                    ); // end thread
        } 
        
	    for(auto && result: results_identical_sequences){result.get();} // waiting for all threads    
        
    }


    string res = "";

    for (auto item : groups)
    {
 
        res.append(item.first);
        res.append(item.second);
        res.append("\n");
    }

    return res;

}






std::vector<std::string> reorderGenes(std::vector<std::string> genes, 
                                     const std::vector<std::string>& priority_names) {
    std::vector<std::string> result;
    std::unordered_set<std::string> remaining(genes.begin(), genes.end());
    
    for (const auto& name : priority_names) {
        if (remaining.count(name)) {
            result.push_back(name);
            remaining.erase(name);
        }
    }
    
    for (const auto& gene : genes) {
        if (remaining.count(gene)) {
            result.push_back(gene);
        }
    }
    
    return result;
}



void main_customize() {
   
    int v_check = 0;
    if (v_output != "") {v_check = 1;}
 
    if (((v_db == "") || (v_check == 0)))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::customize";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);

        help_message (screen_size, 0,   "Goal:      Optimize HLA reference regions for your specific sequencing method.", 1, v_quiet);
        help_message (screen_size, 0,   "           Automatically identifies which genomic positions are reliably", 1, v_quiet);
        help_message (screen_size, 0,   "           sequenced in your dataset to create customized BED files and", 1, v_quiet);
        help_message (screen_size, 0,   "           variant calling motifs. Essential for WES and amplicon data", 1, v_quiet);
        help_message (screen_size, 0,   "           to improve genotyping accuracy by focusing on covered regions.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);

 
        
        v_message = "Usage:     hla-mapper customize -output output_folder <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper customize --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "Input options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-output     [STRING]   Output directory (same used with the 'map' function)", 1, v_quiet);
        help_message (screen_size, 2,   "                       Directory containing mapped data from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper map run. The function will automatically", 1, v_quiet);
        help_message (screen_size, 2,   "                       locate the /map subdirectory within this path.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads    [INTEGER]  Number of processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper auto-detects available CPU cores and", 1, v_quiet);
        help_message (screen_size, 2,   "                       assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "-maxsamples [INTEGER]  Max samples for customization [default: " + to_string(v_maxsamples) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Maximum number of samples analyzed to identify", 1, v_quiet);
        help_message (screen_size, 2,   "                       consistently sequenced genomic positions. Higher", 1, v_quiet);
        help_message (screen_size, 2,   "                       numbers provide more robust customization but", 1, v_quiet);
        help_message (screen_size, 2,   "                       require more computational time.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);



        screen_message (screen_size, 2, "-edgetrim   [INTEGER]  Bases to ignore at amplicon edges [default: 0]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Defines the number of base pairs to ignore at both", 1, v_quiet);
        help_message (screen_size, 2,   "                       the 5' and 3' terminal ends of sequenced regions.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Prevents false positives by masking edge sequencing ", 1, v_quiet);
        help_message (screen_size, 2,   "                       noise, end-dropout, and primer binding site artifacts.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-overlap    [INTEGER]  Min samples supporting a position [default: " + to_string(v_overlap) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Minimum number of samples that must have coverage", 1, v_quiet);
        help_message (screen_size, 2,   "                       at a genomic position for it to be included in", 1, v_quiet);
        help_message (screen_size, 2,   "                       customized references. Higher values = more stringent.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-mindepth   [INTEGER]  Minimum read depth threshold [default: " + to_string(v_mindepth) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Positions must have at least this read depth", 1, v_quiet);
        help_message (screen_size, 2,   "                       to be considered for inclusion in customized.", 1, v_quiet);
        help_message (screen_size, 2,   "                       references. Filters out poorly covered regions.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-depthprop  [FLOAT]    Min depth proportion vs mean [default: " + to_string(v_depthprop) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       For positions passing minimum depth, they must also,", 1, v_quiet);
        help_message (screen_size, 2,   "                       have coverage at least this proportion of the gene's", 1, v_quiet);
        help_message (screen_size, 2,   "                       average depth. Identifies uniformly covered regions.", 1, v_quiet);
        help_message (screen_size, 2,   "                       and excludes dropout-prone positions.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet                Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                       Disables progress messages and verbose logging.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--help                 Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        //       screen_message (screen_size, 2, "-regions    [STRING]   folder with alternative BED files - see manual", 1, v_quiet);

        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "  Default values are optimized for amplicon sequencing.", 1, v_quiet);
        screen_message (screen_size, 0, "  Recommendations:", 1, v_quiet);
        screen_message (screen_size, 0, "  WES: -maxsamples 20 -overlap 5 -mindepth 20", 1, v_quiet);
        screen_message (screen_size, 0, "  WGS Nanopore: -mindepth 5", 1, v_quiet);
        screen_message (screen_size, 0, "  Amplicons: -edgetrim 50", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);

        screen_message (screen_size, 0, "  Customized data improves genotyping accuracy by:", 1, v_quiet);
        screen_message (screen_size, 0, "   - Focusing analysis on reliably sequenced regions ", 1, v_quiet);
        screen_message (screen_size, 0, "   - Excluding problematic positions with inconsistent coverage  ", 1, v_quiet);
        screen_message (screen_size, 0, "   - Creating dataset-specific variant calling parameters  ", 1, v_quiet);


        return;
    }



    int precheck = 1;
    
    debug_message("Checking database - start");

    // checking database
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

    if (precheck == 0){ v_db = ""; main_customize();return; }
	

   
  



    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::customize";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Threads:   " + v_threads;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Samples:   using up to " + to_string(v_maxsamples) + " sample(s)";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Overlap:   a position must be supported by at least " + to_string(v_overlap) + " samples";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Min depth: " + to_string(v_mindepth) + " is the minimum read depth required to support a position";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Min ratio: " + to_string(v_depthprop) + " is the minimum allele depth ratio to support a position";
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    screen_message (screen_size, 0, "", 1, v_quiet);


   if (fileExists(v_output + "/customize/")) {
		v_message = "A previous customize run was detected in this output directory.";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		v_message = "hla-mapper will update only the motifs and identical sequences.";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		v_message = "The existing BED files will not be updated.";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	    screen_message (screen_size, 0, "", 1, v_quiet);
	}


      

    debug_message("Creating output structure - start");
    // Creating output structure
	 string cmd = "mkdir " + v_output;
	 GetStdoutFromCommand(cmd.c_str());
	 cmd = "mkdir " + v_output + "/customize/";
	 GetStdoutFromCommand(cmd.c_str());
    debug_message("Creating output structure - done");


 	string path_bed = v_db + "/genotype/bed";
	map <string,int> valid_genes;
	for (const auto & entry : fs::directory_iterator(path_bed))
    {
        if (base_name(entry.path()).substr(0,1) == ".") {continue;}

		debug_message(entry.path());
		string gene = base_name(entry.path());
		boost::replace_all(gene, ".CDS.bed", "");
		boost::replace_all(gene, ".full.bed", "");
		boost::replace_all(gene, ".exons.bed", "");
		boost::replace_all(gene, ".ignore.bed", "");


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
		}
		bedfile.close();
    }
    debug_message("Loading targets - end");

	
	
	
	   
	// Loading BAM list	
    debug_message("Loading bams - start");
	vector <string> filedb;
	map <string,string> filepaths;
	string path_map = v_output + "/map/";
    v_message = " > Loading BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
	map <string,int> failed_samples;
 
   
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

        if (fileExists(bam_to_include))
        {
            string cmd = v_samtools + " view -H " + bam_to_include;
            string head = GetStdoutFromCommand(cmd.c_str());
            int validbam = 0;
            if (head.find("hla-mapper") != std::string::npos) {validbam = 1;}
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
	
    v_message = " > Detected " + to_string(filedb.size()) + " BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = " > Using a maximum of " + to_string(v_maxsamples) + " samples";
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    debug_message("Loading bams - done");

    
    
	for (auto item : filepaths)
	{
		string sample = item.first;
		string file = item.second;
		ensure_bam_is_indexed(file, " > Indexing BAM for " + sample);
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
    
    
    
    






	v_message = " > Processing ...";
	screen_message (screen_size, 0, v_message, 0, v_quiet);

	//looping targets
//	ThreadPool pool_targets(stoi(v_threads));
	ThreadPool pool_targets(2);
	std::vector< std::future<int> > results_targets;

    vector <string> gene_list;
    for (const auto pair : valid_genes) {
        gene_list.push_back(pair.first);
    }

    vector<string> priority = {"HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DQB1","HLA-DPB1"};
    auto reordered = reorderGenes(gene_list, priority);

	for (auto &item : reordered)
	{
        string gene = item;
        if (gene == "") {continue;}
        
        if (targets.size() > 0)
        {
        		if (targets.find(gene) == targets.end()) {continue;}
        }



        int done = 0;
        int totaltargets = valid_genes.size();

        results_targets.emplace_back(
        pool_targets.enqueue([gene,filedb,filepaths,&done,totaltargets]
        {
            
                int update = 0;
                if (fileExists(v_output + "/customize/" + gene + ".bed")) {update = 1;} 
                
                string bed = v_db + "/genotype/bed/" + gene + ".full.bed";
                if (! fileExists(bed)) {return 1;}


                // loading ignored positions
                string bedig = v_db + "/genotype/bed/" + gene + ".ignore.bed";
                ifstream ig (bedig.c_str());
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
                    string bedig = v_db + "/genotype/bed/" + gene + ".ignore.exome.bed";
                    ifstream ig (bedig.c_str());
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


		
                string full_segment = "";
                string reduced_segment = "";

                ifstream bedfile(bed.c_str());
                string chr = "";
                for( std::string line; getline( bedfile, line ); )
                {
                    if (line == "") {continue;}
                    vector <string> data;
                    boost::split(data,line,boost::is_any_of("\t"));
                    chr = data[0];
                full_segment = data[0] + ":" + data[1] + "-" + data[2];
                int reducedA = stoi(data[1]) + 500;
                int reducedB = stoi(data[2]) - 500;
                reduced_segment = data[0] + ":" + to_string(reducedA) + "-" + to_string(reducedB);
                    break;
                }
                bedfile.close();
                if (chr == "") {return 1;}	

		
		
                if (update == 0) {
                    int segment_size = 200;
                    if (v_exome == 1) {segment_size = 100;}
                
                    int nsamples = v_maxsamples;
                    if (filedb.size() < v_maxsamples) {nsamples = filedb.size();}
                    string best_segment = findBestExomeCoverageRegion(filedb, reduced_segment, nsamples, segment_size, 5);

                    if (best_segment == "") {return 1;}
                    vector <string> ncopy_regions;
                    boost::split(ncopy_regions,best_segment,boost::is_any_of(","));


                    ofstream outbedncopy;
                    string outbedfilencopy = v_output + "/customize/" + gene + ".ncopy.bed";
                    outbedncopy.open (outbedfilencopy.c_str());

                    for (auto nregion : ncopy_regions)
                    {
                        vector <string> best_split;			
                        boost::split(best_split,nregion,boost::is_any_of(":"));
                        string field1 = best_split[0];
                        string field2 =  best_split[1];       
                        boost::split(best_split,field2,boost::is_any_of("-"));
                        field2 =  best_split[0];
                        string field3 =  best_split[1];
                        outbedncopy << field1 << "\t" << field2 << "\t" << field3 << endl;
                    }
                    outbedncopy.close();		
                }
		
		
                string bam = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".bam";
                if (! fileExists(bam)) {return 1;}


 
                map <int,int> exon_positions;
                if (v_exome == 1) {
                    string cdsbed = v_db + "/genotype/bed/" + gene + ".CDS.bed";
                    if (! fileExists(bed)) {return 1;}
                    ifstream bedfile(cdsbed.c_str());
                    for( std::string line; getline( bedfile, line ); )
                    {
                        if (line == "") {continue;}
                        vector <string> data;
                        boost::split(data,line,boost::is_any_of("\t"));
                        int start = stoi(data[1]);
                        int end = stoi(data[2]);
                        for (int a = start; a <= end; a++) {exon_positions[a] = 1;}
                    }
                    bedfile.close();
                }

	            string outbedfile = v_output + "/customize/" + gene + ".bed";
		
                if (update == 0) {

                    int count = 0;
                    map <string,string> valids_per_sample;
                    for (auto ind : filepaths)
                    {
                        string sample = ind.first;
                        string bam = ind.second;

                        debug_message("Processing sample " + sample);

                        string depcmd = v_samtools  + " depth -a --excl-flags SECONDARY -Q 10 -J -b " + bed + " " + bam;
                        string depout = GetStdoutFromCommand(depcmd);
                        if (depout == "") {continue;}

                        vector <string> depvec;
                        boost::split(depvec,depout,boost::is_any_of("\n"));
                        int sum = 0;
                        int valid = 0;
                        vector <int> deplist;
                        for (auto line : depvec)
                        {
                            if (line == "") {continue;}
                            vector <string> fields;
                            boost::split(fields,line,boost::is_any_of("\t"));
                            int dep = stoi(fields[2]);
                            int pos = stoi(fields[1]);

                            if (ignored_positions.find(pos) != ignored_positions.end()) {continue;}

                            if (v_exome == 1) { if (exon_positions.find(pos) == exon_positions.end()) { continue;} }
                            
                            if (dep >= 5)
                            {
                                sum = sum + dep;
                                deplist.push_back(dep);
                                valid++;
                            }
                        }
                        float cov = float(sum)/ float(valid);
                        if (valid == 0) {cov = 0;}

                        v_message = gene + "\t" + sample + "\t" + to_string(cov);
                        debug_message(v_message);

                        if (((gene == "HLA-H") || (gene == "HLA-DRB5")) || ((gene == "HLA-DRB4") || (gene == "HLA-DRB3")))
                        {
                            if (cov < 5) {continue;}
                        }
                        else {
                            if (cov < 20) {continue;}
                        } 

                        int limit = (cov * v_depthprop);

                        if (limit < v_mindepth) {limit = v_mindepth;}
                        vector <int> valid_positions;
                        for (auto line : depvec)
                        {
                            if (line == "") {continue;}
                            vector <string> fields;
                            boost::split(fields,line,boost::is_any_of("\t"));
                            int dep = stoi(fields[2]);
                            int pos = stoi(fields[1]);
                        
                            if (ignored_positions.find(pos) != ignored_positions.end()) {continue;}

                            if (dep >= limit)
                            {
                                valids_per_sample[sample].append(";" + fields[1]);
                            }
                        }
                        debug_message("Depth analysis done");

                        count++;
                        if (count >= 10) {break;}
                        
                    }


                    debug_message("Loop over samples done");
                    if (v_debug == 1) {
                        for (auto item : valids_per_sample)
                        {
                            cout << item.first << "\t" << item.second << "\n";
                        }
                    }




                    map<int, int> position_count;
                    // Parse all samples and count position occurrences
                    for (const auto& sample : valids_per_sample) {
                        const string& positions_str = sample.second;
                        
                        // Skip the first empty element and parse positions
                        stringstream ss(positions_str);
                        string pos_str;
                        
                        while (getline(ss, pos_str, ';')) {
                            if (!pos_str.empty()) {
                                int pos = stoi(pos_str);
                                position_count[pos]++;
                            }
                        }
                    }
                
                    // Find positions supported by at least 3 samples
                    int support = 3;
                    if (filedb.size() < 3) {support = filedb.size();}
                    vector<int> valid_positions;
                    for (const auto& pc : position_count) {
                        if (pc.second >= support) {
                            valid_positions.push_back(pc.first);
                        }
                    }
                
                    sort(valid_positions.begin(), valid_positions.end());
    
                    // Create intervals from consecutive positions
                    vector<pair<int, int>> intervals;
                    
                    if (!valid_positions.empty()) {
                        int interval_start = valid_positions[0];
                        int interval_end = valid_positions[0];
                        
                        for (size_t i = 1; i < valid_positions.size(); i++) {
                            if (valid_positions[i] == interval_end + 1) {
                                // Consecutive position, extend current interval
                                interval_end = valid_positions[i];
                            } else {
                                // Gap found, close current interval and start new one
                                intervals.push_back({interval_start, interval_end});
                                interval_start = valid_positions[i];
                                interval_end = valid_positions[i];
                            }
                        }
                        
                        // Add the last interval
                        intervals.push_back({interval_start, interval_end});
                    }
            
                    debug_message("Finding intervals done");


                    if (v_edgetrim > 0 && !intervals.empty()) {
                        // Trim from the 5' end (start of the first interval)
                        int trim_left = v_edgetrim;
                        while (trim_left > 0 && !intervals.empty()) {
                            int segment_len = intervals.front().second - intervals.front().first + 1;
                            if (segment_len <= trim_left) {
                                trim_left -= segment_len;
                                intervals.erase(intervals.begin()); // Entire segment deleted
                            } else {
                                intervals.front().first += trim_left;
                                trim_left = 0;
                            }
                        }

                        // Trim from the 3' end (end of the last interval)
                        int trim_right = v_edgetrim;
                        while (trim_right > 0 && !intervals.empty()) {
                            int segment_len = intervals.back().second - intervals.back().first + 1;
                            if (segment_len <= trim_right) {
                                trim_right -= segment_len;
                                intervals.pop_back(); // Entire segment deleted
                            } else {
                                intervals.back().second -= trim_right;
                                trim_right = 0;
                            }
                        }
                    }


                    if ( intervals.size() == 0)
                    {
                        mtx_motif.lock();
                        v_message = "     - " + gene + " not detected.";
                        screen_message (screen_size, 0, v_message, 1, v_quiet);

                        done++;
                        float progress = (float(done) / float(totaltargets)) * 100;
                        int progressint = int(progress);

                        v_message = " > Processing ... " + to_string(progressint) + " %";
                        screen_message (screen_size, 0, v_message, 0, v_quiet);

                        mtx_motif.unlock();
                        return 1;
                    }

                    ofstream outbed;
                    outbed.open (outbedfile.c_str());

                        for (size_t i = 0; i < intervals.size(); i++) {
                            outbed << chr << "\t" << intervals[i].first << "\t" << intervals[i].second << "\n";
                        }
                    
                    outbed.close();

                    if (v_debug == 1)
                    {
                        cout << "Unified intervals supported by " << support << " samples:" << endl;
                    
                        for (size_t i = 0; i < intervals.size(); i++) {
                            if (i > 0) cout << ";";
                            cout << chr << "\t" << intervals[i].first << "\t" << intervals[i].second << "\n";
                        }
                        cout << endl;
                    }

	            } // end update



                string outsam = v_output + "/customize/" + gene + ".sam";
                string outfas = v_output + "/customize/" + gene + ".fas";
                string cmd_sam = v_samtools + " view -L " + outbedfile + " -o " + outsam + " " + bam;
                string out = GetStdoutFromCommand(cmd_sam);

                extractFragmentsFromSAM(outsam, outbedfile, outfas);

                debug_message("Starting detection of identical alleles ...");
                string group = IdenticalAllelesCores2(outfas);
        
	
                ofstream outids;
                string outifsfile = v_output + "/customize/" + gene + ".identical_sequences.txt";
                outids.open (outifsfile .c_str());
                outids << group << endl;
                outids.close();

                map <string,int> alleles_to_skip;
                map <string,string> allele_identity;
                vector <string> data;
                boost::split(data,group,boost::is_any_of("\n"));
                for (auto line : data)
                {
                    vector <string> alleles;
                    boost::split(alleles,line,boost::is_any_of(";"));
                    for (int b = 1; b < alleles.size(); b++)
                    {
                        alleles_to_skip[alleles[b]] = 1;
                        allele_identity[alleles[0]].append(";" + alleles[b]);
                    }
                }

		

                int motif_select_size = 25;
                ifstream fasta(outfas.c_str());
                string id = "";
                map <string,int> motif_count;
                map <string,string> motifs_per_allele;

                for( std::string line; getline( fasta, line ); )
                {
                    if (line == ""){continue;}
                    if (line.substr(0,1)==">") {
                        vector <string> data;
                        boost::split(data,line,boost::is_any_of("_"));
                        id = data[1];
                        continue;
                    }

                    if (line.size() < motif_select_size) {continue;}

                    if (alleles_to_skip.find(id) != alleles_to_skip.end()) {continue;}
                    for (int a = 0; a < (line.size() - motif_select_size);a++)
                    {
                        string sub = line.substr(a,motif_select_size);
                        motif_count[sub]++;
                        motifs_per_allele[id].append(";" + sub);
                    }

                }
        		fasta.close();


                ofstream outmotif;
                string outmotifile = v_output + "/customize/" + gene + ".customized_motifs.txt";
                outmotif.open (outmotifile .c_str());

                ofstream outmotiffull;
                string outmotifilefull = v_output + "/customize/" + gene + ".customized_motifs.full.txt";
                outmotiffull.open (outmotifilefull .c_str());


                for (auto item : motifs_per_allele)
                {
                    string id = item.first;
                    string motifs = item.second;
                    vector <string> data;
                    boost::split(data,motifs,boost::is_any_of(";"));
                    map <int,string> scored_hits;
                    for (auto sub : data)
                    {
                        if (sub == ""){continue;}
                        int hit = motif_count[sub];
                        scored_hits[hit].append(";" + sub);
                    }

                    vector <string> valid_hits;
                    for (auto item : scored_hits)
                    {
                        vector <string> data;
                        boost::split(data,item.second,boost::is_any_of(";"));
                        for (auto sub : data)
                        {
                            if (sub == "") {continue;}
                            valid_hits.push_back(sub);
                        }
                        if (valid_hits.size() >= 10) {break;}
                    }
                    
                    string line = "";
                    int count = 0;
                    for (auto sub : valid_hits)
                    {
                        line.append("," + sub);
                        count++;
                        if (count == 10) {break;}
                    }
                    outmotif << "ref_" << id << "\t";
                    outmotif << line.substr(1);
                    outmotif << endl;

                    outmotiffull << "ref_" << id << "\t";
                    outmotiffull << line.substr(1);
                    outmotiffull << endl;

                    
                    if (allele_identity.find(id) != allele_identity.end())
                    {
                        vector <string> list;
                        boost::split(list,allele_identity[id],boost::is_any_of(";"));
                        for (auto allele : list)
                        {
                            if (allele == "") {continue;}	
                                outmotiffull << "ref_" << allele << "\t";
                                outmotiffull << line.substr(1);
                                outmotiffull << endl;			
                        }
                    }
                    
                }
                outmotif.close();
                outmotiffull.close();

                mtx_motif.lock();
                removefile(outfas,v_debug);
                removefile(outsam,v_debug);
                done++;
                float progress = (float(done) / float(totaltargets)) * 100;
                int progressint = int(progress);

                    v_message = " > Processing ... " + to_string(progressint) + " %";
                    screen_message (screen_size, 0, v_message, 0, v_quiet);

                mtx_motif.unlock();
                return 1;
        })
        ); // end thread
    } // gene loop

	for(auto && result: results_targets){result.get();} // waiting for all threads



	v_message = " > Processing ... done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);

	
	v_message = "Analysis complete.";
	screen_message (screen_size, 0, v_message, 1, v_quiet);

}  // end function
