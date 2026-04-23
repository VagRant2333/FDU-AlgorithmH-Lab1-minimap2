#include <iostream>
#include <string>
#include <unordered_map>
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <utility>


using namespace std;

/*
Algorithm H Lab1
邱深凌 24300240123
use minimap2 （modified)
https://pmc.ncbi.nlm.nih.gov/articles/PMC6137996/
https://github.com/lh3/minimap2
minimap2 first use minimizer to get seeds, then seeding, build hashmap anchors
then dp on anchors and align
hash(minimizer)->[ref id, pos]
to each minimizer, build anchor(x, y, w), means ref[x-w+1, x] match query[y-w+1, y]
in chaining, f[i] = max(w_i, max over j < i of (f[j] + a(j,i) = b(j,i)) ), where a(j,i) means connect each anchor's gain
so, either build a new train, or connect each k-mer
for a9j,i), min{w_i, min(y_i - y_j, x_i - x_j)}
for b(j,i), def l = (y_i - y_j) - (x_i - x_j), then if l = 0, b(j,i) = 0; else = 0.01*w*l + 0.5 log_2 l


in this lab, to find longer than 30 and precise cut,
basclly, first find k-mers(k length cut) between query-ref pair in both orientations
then merge nearby k-mer into longer exact anchors
then as minimap2 do, chain
use clusters anchors with similar diagonals and chains anchors inside each cluster
then use dp to get answer that donot overlap
then clean up
diagonal refinement, conservative merging

query1 and query2 use different parames


complexity:
build the k-mer index = O(|ref| * k)
get seeds = O(|query| / step + number_of_hits)
chain anchors inside one cluster = O(cluster_size^2)
chain candidate = O(candidate_count^2)
dp = O(block_count * state_count^2 + block_seeding_work)
*/

enum class Orientation
{
    Forward,
    Reverse
};

struct Seed
{
    Orientation orientation = Orientation::Forward; // defaulst to forward
    int q = 0; // k-mer start in query
    int ref_anchor = 0; // when forward, save ref start,, when reverse save right start
    int diag = 0; // query and ref's relative delta, (y_i - y_j) - (x_i - x_j)
    // when forward, diag = ref_pos - q, when reverse = ref_anchor + q
};

struct Anchor
{
    Orientation orientation = Orientation::Forward;
    int q0 = 0; // query l
    int q1 = 0;
    int r0 = 0; // ref l
    int r1 = 0;
    int t0 = 0; // transformed len, if forward, t = r, if reverse, t = ref_len -r - 1
    int t1 = 0;

    int length() const { return q1 - q0 + 1; }
    int diag_value() const { return t0 - q0; } // after transform diag
};

struct Cluster // save anchors of almost colinear
{
    Orientation orientation = Orientation::Forward;
    vector<int> anchor_ids;
    double diag_mean = 0.0;
    int q0 = 0;
    int q1 = 0;
    int t0 = 0;
    int t1 = 0;
};

struct Candidate // cluster dp output, for candidate dp
{
    Orientation orientation = Orientation::Forward;
    vector<int> anchor_ids;
    double score = 0.0;
    double identity_lower = 0.0;
    int exact_covered = 0;
    int q0 = 0;
    int q1 = 0;
    int t0 = 0;
    int t1 = 0;
    int r0 = 0;
    int r1 = 0;

    int q_length() const { return q1 - q0 + 1; }
    int t_length() const { return t1 - t0 + 1; }
};

struct BlockState // for block dp, save dp info
{
    Orientation orientation = Orientation::Forward;
    int q0 = 0;
    int q1 = 0;
    int diag = 0;
    int support = 0;
};

struct Segment // for output
{
    Orientation orientation = Orientation::Forward;
    int q0 = 0;
    int q1 = 0;
    int t0 = 0;
    int t1 = 0;
    int r0 = 0;
    int r1 = 0;
    double score = 0.0;

    int q_length() const { return q1 - q0 + 1; }
    int t_length() const { return t1 - t0 + 1; }
};



// k-mer index
// one k-mer point to every ref pos

using KmerIndex = unordered_map<uint64_t, vector<int>>;


const string g_fasta_path = "fasta_file/Lab1.fasta";
const string g_results_dir = "results";


// global param

int g_k = 11; // seed length
int g_step = 1; // stride when scan query k-mer
int g_max_occ = 20;  // discard ref dupilicate k-mers
int g_min_anchor_len = 18; // min exact anchor
int g_diag_tol = 18;  // allowed diag in cluster
int g_cluster_query_gap = 120; // max query gap when attach anchor to cluster
int g_cluster_ref_gap = 120; // max transformed reference gap when attach anchor to cluster
int g_overlap_tol = 10; // tolerated overlap during chaining
double g_link_gap_penalty = 0.35; // penalty for long gaps inside anchor chain
double g_link_diff_penalty = 1.5; // penalty for query/ref gap imbalance
double g_link_overlap_penalty = 4.0; // penalty for local overlap
double g_link_open_penalty = 8.0; // penalty for open a new gap
double g_segment_penalty = 22.0; // cost for candidate segment
double g_global_overlap_penalty = 1.0; // penalty for final candidate chain
int g_min_segment_len = 45; // ignore too short segment
double g_min_identity_lower = 0.45; // coarse lower bound
double g_min_candidate_score = 12.0; // coarse score threshold before final chaining
int g_merge_query_gap = 100; // max query gap when merge segment
int g_merge_ref_gap = 100; // max transformed reference gap when merge segment
int g_merge_gap_diff = 20; // gap imbalance allowed during merge
double g_merge_min_identity = 0.74; // local identity needed to merge
int g_max_candidates = 192; // cap on total candidate pool

// block dp parameters
int g_block_size = 100; // query size of one coarse block
int g_block_top_k = 4; // keep diag per block
int g_block_support_floor = 16; // ignore diagonals with very weak k-mer support
int g_block_strong_support = 36; // direct candidates thredhold
int g_block_open_penalty = 22; // start new dp group cost
int g_block_flip_penalty = 35; // change orientation is expensive
int g_block_diag_tol = 8; // nearby blocks may drift by this many diagonal units
int g_refine_radius = 8; // final local diagonal search radius

void set_query1_params()
{
    // query1
    // short and fragmented
    // use smaller seeds and small block dp patch
    g_k = 11;
    g_step = 1;
    g_max_occ = 20;
    g_min_anchor_len = 18;
    g_diag_tol = 18;
    g_cluster_query_gap = 120;
    g_cluster_ref_gap = 120;
    g_overlap_tol = 10;
    g_link_gap_penalty = 0.35;
    g_link_diff_penalty = 1.5;
    g_link_overlap_penalty = 4.0;
    g_link_open_penalty = 8.0;
    g_segment_penalty = 22.0;
    g_global_overlap_penalty = 1.0;
    g_min_segment_len = 45;
    g_min_identity_lower = 0.45;
    g_min_candidate_score = 12.0;
    g_merge_query_gap = 100;
    g_merge_ref_gap = 100;
    g_merge_gap_diff = 20;
    g_merge_min_identity = 0.74;
    g_max_candidates = 192;

    g_block_size = 100;
    g_block_top_k = 4;
    g_block_support_floor = 16;
    g_block_strong_support = 36;
    g_block_open_penalty = 22;
    g_block_flip_penalty = 35;
    g_block_diag_tol = 8;
    g_refine_radius = 8;
}

void set_query2_params()
{
    // query2
    // long and large clean block
    // use larger seeds and strict filter, larger dp
    g_k = 13;
    g_step = 2;
    g_max_occ = 10;
    g_min_anchor_len = 40;
    g_diag_tol = 20;
    g_cluster_query_gap = 220;
    g_cluster_ref_gap = 220;
    g_overlap_tol = 16;
    g_link_gap_penalty = 0.38;
    g_link_diff_penalty = 1.8;
    g_link_overlap_penalty = 5.0;
    g_link_open_penalty = 10.0;
    g_segment_penalty = 25.0;
    g_global_overlap_penalty = 0.95;
    g_min_segment_len = 80;
    g_min_identity_lower = 0.55;
    g_min_candidate_score = 28.0;
    g_merge_query_gap = 180;
    g_merge_ref_gap = 180;
    g_merge_gap_diff = 28;
    g_merge_min_identity = 0.75;
    g_max_candidates = 256;

    g_block_size = 200;
    g_block_top_k = 4;
    g_block_support_floor = 40;
    g_block_strong_support = 90;
    g_block_open_penalty = 26;
    g_block_flip_penalty = 42;
    g_block_diag_tol = 12;
    g_refine_radius = 12;
}



int base_bits(char base)
{
    switch (base)
    {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    }
    return 0;
}

char complement(char base)
{
    switch (base)
    {
    case 'A':
        return 'T';
    case 'C':
        return 'G';
    case 'G':
        return 'C';
    case 'T':
        return 'A';
    }
    return 'T';
}

// k-mer encoder
// each base uses two bits, make k-mer one integer key
// O(|seq|)in time and space
string reverse_complement(const string &seq)
{
    // build the reverse complement explicitly
    // the transformed coordinate system later reuses this same orientation idea
    string out(seq.size(), 'A');
    for (int i = 0; i < static_cast<int>(seq.size()); ++i)
    // note that if no static_cast, vscode call warning
    // all the following all use static_cast
    {
        out[static_cast<int>(seq.size()) - 1 - i] = complement(seq[i]);
    }
    return out;
}

// encode seq[start, start+k-1] to a 2k bit length int
// time O(k), space O(1)
uint64_t encode_kmer(const string &seq, int start, int k)
{
    // shift by two bits and append the next base
    // after k steps we get one compact integer key
    uint64_t code = 0;
    for (int i = 0; i < k; ++i)
    {
        code <<= 2U;
        code |= static_cast<uint64_t>(base_bits(seq[start + i]));
    }
    return code;
}

// time O(k), space O(1)
uint64_t encode_reverse_complement_kmer(const string &seq, int start, int k)
{
    // read the query k-mer from right to left
    // complement each base on the fly
    // this gives the same key as indexing the reverse-complement string
    uint64_t code = 0;
    for (int i = k - 1; i >= 0; --i)
    {
        code <<= 2U;
        code |= static_cast<uint64_t>(base_bits(complement(seq[start + i])));
    }
    return code;
}

// O(total_input_size) both time and space
map<string, string> read_fasta()
{
    ifstream input(g_fasta_path);
    map<string, string> sequences;

    string line;
    string current_name;
    while (getline(input, line))
    {
        if (line.empty())
        {
            continue;
        }
        if (line[0] == '>')
        {
            current_name = line.substr(1);
            sequences[current_name] = "";
        }
        else if (!current_name.empty())
        {
            sequences[current_name] += line;
        }
    }
    return sequences;
}

// seed stage
// for each idx in ref, build k-mers
// first count all reference k-mers, then pass again, to keep only non-repetitive ones
// O(|ref| * k) in time, O(|ref|) in space 
KmerIndex build_kmer_index(const string &ref)
{
    unordered_map<uint64_t, int> counts;
    counts.reserve(ref.size() * 2U);

    // first pass
    // count how many times each k-mer appears in the reference
    for (int ref_pos = 0; ref_pos + g_k <= static_cast<int>(ref.size()); ++ref_pos)
    {
        ++counts[encode_kmer(ref, ref_pos, g_k)];
    }

    KmerIndex index;
    index.reserve(counts.size());

    // second pass
    // keep only low-frequency k-mers and record their positions
    for (int ref_pos = 0; ref_pos + g_k <= static_cast<int>(ref.size()); ++ref_pos)
    {
        uint64_t code = encode_kmer(ref, ref_pos, g_k);
        if (counts[code] <= g_max_occ)
        {
            index[code].push_back(ref_pos);
        }
    }
    return index;
}

// query every query k-mer in both orientations
// forward seeds use the original reference coordinate
// reverse seeds store the right end in the original reference, which matches the later reverse formulas
// O(|query| / step + number_of_hits)
vector<Seed> generate_seeds(const string &query, const KmerIndex &index)
{
    vector<Seed> seeds;
    seeds.reserve(query.size() * 2U);

    // scan the query with step g_step
    // each query k-mer is looked up once in forward orientation and once in reverse orientation
    for (int q = 0; q + g_k <= static_cast<int>(query.size()); q += g_step)
    {
        uint64_t forward_code = encode_kmer(query, q, g_k);
        auto forward_it = index.find(forward_code);
        if (forward_it != index.end())
        {
            for (int ref_pos : forward_it->second)
            {
                seeds.push_back({Orientation::Forward, q, ref_pos, ref_pos - q});
            }
        }

        uint64_t reverse_code = encode_reverse_complement_kmer(query, q, g_k);
        auto reverse_it = index.find(reverse_code);
        if (reverse_it != index.end())
        {
            for (int ref_pos : reverse_it->second)
            {
                int ref_anchor = ref_pos + g_k - 1;
                seeds.push_back({Orientation::Reverse, q, ref_anchor, ref_anchor + q});
            }
        }
    }
    return seeds;
}

void finalize_anchor_coordinates(Anchor &anchor, int ref_len)
{
    // t0 and t1 are the transformed reference coordinates
    // forward uses the original coordinates
    // reverse uses the coordinates on reverse_complement(reference)
    if (anchor.orientation == Orientation::Forward)
    {
        anchor.t0 = anchor.r0;
        anchor.t1 = anchor.r1;
    }
    else
    {
        anchor.t0 = ref_len - 1 - anchor.r1;
        anchor.t1 = ref_len - 1 - anchor.r0;
    }
}

// extend one merged seed run into a maximal exact match
// O(extended_length)
void extend_exact_anchor(Anchor &anchor, const string &query, const string &ref)
{
    if (anchor.orientation == Orientation::Forward)
    {
        while (anchor.q0 > 0 && anchor.r0 > 0 && query[anchor.q0 - 1] == ref[anchor.r0 - 1])
        {
            --anchor.q0;
            --anchor.r0;
        }
        while (anchor.q1 + 1 < static_cast<int>(query.size()) &&
               anchor.r1 + 1 < static_cast<int>(ref.size()) &&
               query[anchor.q1 + 1] == ref[anchor.r1 + 1])
        {
            ++anchor.q1;
            ++anchor.r1;
        }
        return;
    }

    while (anchor.q0 > 0 && anchor.r1 + 1 < static_cast<int>(ref.size()) &&
           query[anchor.q0 - 1] == complement(ref[anchor.r1 + 1]))
    {
        --anchor.q0;
        ++anchor.r1;
    }
    while (anchor.q1 + 1 < static_cast<int>(query.size()) && anchor.r0 > 0 &&
           query[anchor.q1 + 1] == complement(ref[anchor.r0 - 1]))
    {
        ++anchor.q1;
        --anchor.r0;
    }
}

// merge seeds that stay on the same diagonal into one anchor
// O(seed_count log seed_count)
vector<Anchor> extract_anchors(vector<Seed> seeds, const string &query, const string &ref)
{
    // sort by orientation, then by diagonal, then by query position
    // this makes same-diagonal runs consecutive
    sort(seeds.begin(), seeds.end(), [](const Seed &seed1, const Seed &seed2)
         {
        if (seed1.orientation != seed2.orientation) {
            return seed1.orientation < seed2.orientation;
        }
        if (seed1.diag != seed2.diag) {
            return seed1.diag < seed2.diag;
        }
        if (seed1.q != seed2.q) {
            return seed1.q < seed2.q;
        }
        return seed1.ref_anchor < seed2.ref_anchor; });

    vector<Anchor> anchors;
    anchors.reserve(seeds.size() / 2U + 1U);
    bool has_current = false;
    Anchor current;
    int current_diag = 0;

    auto flush_current = [&]()
    {
        if (!has_current)
        {
            return;
        }

        // after one same-diagonal run ends
        // extend it to a maximal exact match
        extend_exact_anchor(current, query, ref);
        finalize_anchor_coordinates(current, static_cast<int>(ref.size()));
        if (current.length() >= g_min_anchor_len)
        {
            anchors.push_back(current);
        }
        has_current = false;
    };

    for (const Seed &seed : seeds)
    {
        // turn one seed into a length-k mini anchor first
        Anchor next;
        next.orientation = seed.orientation;
        next.q0 = seed.q;
        next.q1 = seed.q + g_k - 1;
        if (seed.orientation == Orientation::Forward)
        {
            next.r0 = seed.ref_anchor;
            next.r1 = seed.ref_anchor + g_k - 1;
        }
        else
        {
            next.r0 = seed.ref_anchor - g_k + 1;
            next.r1 = seed.ref_anchor;
        }

        if (!has_current)
        {
            current = next;
            current_diag = seed.diag;
            has_current = true;
            continue;
        }

        if (next.orientation == current.orientation && seed.diag == current_diag &&
            next.q0 <= current.q1 + 1)
        {
            // still on the same diagonal run
            // just enlarge the current mini anchor
            current.q1 = max(current.q1, next.q1);
            current.r0 = min(current.r0, next.r0);
            current.r1 = max(current.r1, next.r1);
            continue;
        }

        flush_current();
        current = next;
        current_diag = seed.diag;
        has_current = true;
    }
    flush_current();

    sort(anchors.begin(), anchors.end(), [](const Anchor &anchor1, const Anchor &anchor2)
         { return tie(anchor1.orientation, anchor1.q0, anchor1.q1, anchor1.r0, anchor1.r1) <
                  tie(anchor2.orientation, anchor2.q0, anchor2.q1, anchor2.r0, anchor2.r1); });

    // unique only removes consecutive equal items
    // so we sort first, then unique compacts the kept anchors to the front, and erase drops the tail
    // erase(unique(...))
    anchors.erase(unique(anchors.begin(), anchors.end(),
                         [](const Anchor &anchor1, const Anchor &anchor2)
                         {
                             return anchor1.orientation == anchor2.orientation &&
                                    anchor1.q0 == anchor2.q0 && anchor1.q1 == anchor2.q1 &&
                                    anchor1.r0 == anchor2.r0 && anchor1.r1 == anchor2.r1;
                         }),
                  anchors.end());
    return anchors;
}

// cluster stage
// anchors in one cluster should be roughly collinear
// O(anchor_count * cluster_count), which is small here because anchor_count is already filtered
vector<Cluster> cluster_anchors(const vector<Anchor> &anchors)
{
    vector<int> order(anchors.size());
    for (int i = 0; i < static_cast<int>(anchors.size()); ++i)
    {
        order[i] = i;
    }

    // longer anchors go earlier when query starts are tied
    // this helps the cluster center get pulled by stronger anchors first
    sort(order.begin(), order.end(), [&](int anchor_id1, int anchor_id2)
         {
        if (anchors[anchor_id1].q0 != anchors[anchor_id2].q0) {
            return anchors[anchor_id1].q0 < anchors[anchor_id2].q0;
        }
        if (anchors[anchor_id1].length() != anchors[anchor_id2].length()) {
            return anchors[anchor_id1].length() > anchors[anchor_id2].length();
        }
        return anchors[anchor_id1].t0 < anchors[anchor_id2].t0; });

    vector<Cluster> clusters;
    clusters.reserve(anchors.size());
    for (int anchor_id : order)
    {
        const Anchor &anchor = anchors[anchor_id];

        // try to attach the anchor to one existing cluster
        // the best cluster is the one with the smallest combined gap and diagonal cost
        // limit lookback to bound complexity to O(A * constant)
        int best_cluster_id = -1;
        double best_cost = numeric_limits<double>::max();

        int start_cluster = max(0, static_cast<int>(clusters.size()) - 64);
        for (int cluster_id = start_cluster; cluster_id < static_cast<int>(clusters.size()); ++cluster_id)
        {
            Cluster &cluster = clusters[cluster_id];
            if (cluster.orientation != anchor.orientation)
            {
                continue;
            }
            if (anchor.q0 > cluster.q1 + g_cluster_query_gap)
            {
                continue;
            }
            if (anchor.t0 > cluster.t1 + g_cluster_ref_gap)
            {
                continue;
            }

            double diag_diff = abs(static_cast<double>(anchor.diag_value()) - cluster.diag_mean);
            if (diag_diff > g_diag_tol)
            {
                continue;
            }

            int q_gap = max(0, anchor.q0 - cluster.q1 - 1);
            int t_gap = max(0, anchor.t0 - cluster.t1 - 1);
            double cost = diag_diff * 4.0 + static_cast<double>(q_gap + t_gap);
            if (cost < best_cost)
            {
                best_cost = cost;
                best_cluster_id = cluster_id;
            }
        }

        if (best_cluster_id < 0)
        {
            // no cluster is compatible
            // start a new cluster from this anchor
            Cluster cluster;
            cluster.orientation = anchor.orientation;
            cluster.anchor_ids.push_back(anchor_id);
            cluster.diag_mean = static_cast<double>(anchor.diag_value());
            cluster.q0 = anchor.q0;
            cluster.q1 = anchor.q1;
            cluster.t0 = anchor.t0;
            cluster.t1 = anchor.t1;
            clusters.push_back(cluster);
            continue;
        }

        Cluster &cluster = clusters[best_cluster_id];
        // update the cluster summary after inserting this anchor
        double count = static_cast<double>(cluster.anchor_ids.size());
        cluster.diag_mean =
            (cluster.diag_mean * count + static_cast<double>(anchor.diag_value())) / (count + 1.0);
        cluster.anchor_ids.push_back(anchor_id);
        cluster.q0 = min(cluster.q0, anchor.q0);
        cluster.q1 = max(cluster.q1, anchor.q1);
        cluster.t0 = min(cluster.t0, anchor.t0);
        cluster.t1 = max(cluster.t1, anchor.t1);
    }
    return clusters;
}

double link_penalty(const Anchor &anchor1, const Anchor &anchor2)
{
    // q_gap and t_gap describe how far apart the two anchors are
    // negative values mean overlap
    int q_gap = anchor2.q0 - anchor1.q1 - 1;
    int t_gap = anchor2.t0 - anchor1.t1 - 1;
    if (q_gap < -g_overlap_tol || t_gap < -g_overlap_tol)
    {
        return numeric_limits<double>::infinity();
    }

    int pos_q_gap = max(0, q_gap);
    int pos_t_gap = max(0, t_gap);
    double penalty = 0.0;
    if (pos_q_gap > 0 || pos_t_gap > 0)
    {
        penalty += g_link_open_penalty;
    }
    penalty += g_link_gap_penalty * static_cast<double>(max(pos_q_gap, pos_t_gap));
    penalty += g_link_diff_penalty * static_cast<double>(abs(pos_q_gap - pos_t_gap));
    penalty +=
        g_link_overlap_penalty * static_cast<double>(max(0, -q_gap) + max(0, -t_gap));
    return penalty;
}

int union_query_coverage(const vector<const Anchor *> &anchors)
{
    if (anchors.empty())
    {
        return 0;
    }

    // anchors may still overlap a little
    // this union length is a lower bound on how many query bases are explained exactly
    int covered = 0;
    int last_q = -1;
    for (const Anchor *anchor : anchors)
    {
        int begin = max(anchor->q0, last_q + 1);
        if (begin <= anchor->q1)
        {
            covered += anchor->q1 - begin + 1;
            last_q = max(last_q, anchor->q1);
        }
    }
    return covered;
}

// chain anchors inside one cluster
// O(m^2) dp over anchors ordered by query position
Candidate build_candidate(const Cluster &cluster, const vector<Anchor> &anchors, int ref_len)
{
    vector<int> anchor_ids = cluster.anchor_ids;

    // order anchors in a chain-friendly way
    // the dp below only looks backward
    sort(anchor_ids.begin(), anchor_ids.end(), [&](int anchor_id1, int anchor_id2)
         {
        if (anchors[anchor_id1].q0 != anchors[anchor_id2].q0) {
            return anchors[anchor_id1].q0 < anchors[anchor_id2].q0;
        }
        if (anchors[anchor_id1].t0 != anchors[anchor_id2].t0) {
            return anchors[anchor_id1].t0 < anchors[anchor_id2].t0;
        }
        return anchors[anchor_id1].length() > anchors[anchor_id2].length(); });

    int n = static_cast<int>(anchor_ids.size());
    vector<double> dp(n, 0.0);
    vector<int> parent(n, -1);
    int best_id = -1;
    double best_score = -numeric_limits<double>::infinity();

    for (int i = 0; i < n; ++i)
    {
        const Anchor &anchor2 = anchors[anchor_ids[i]];

        // a chain can always start from this anchor alone
        dp[i] = static_cast<double>(anchor2.length());
        
        // limit lookback to bound complexity to O(u * constant)
        int start_j = max(0, i - 64);
        for (int j = start_j; j < i; ++j)
        {
            const Anchor &anchor1 = anchors[anchor_ids[j]];
            if (anchor1.q0 >= anchor2.q0 || anchor1.t0 >= anchor2.t0)
            {
                continue;
            }

            // try to append anchor2 after anchor1
            // the score gain is anchor length minus the link penalty
            double penalty = link_penalty(anchor1, anchor2);
            if (!isfinite(penalty))
            {
                continue;
            }
            double score = dp[j] + static_cast<double>(anchor2.length()) - penalty;
            if (score > dp[i])
            {
                dp[i] = score;
                parent[i] = j;
            }
        }
        if (dp[i] > best_score)
        {
            best_score = dp[i];
            best_id = i;
        }
    }

    Candidate candidate;
    candidate.orientation = cluster.orientation;
    if (best_id < 0)
    {
        candidate.score = -1.0;
        return candidate;
    }

    vector<int> chain_ids;
    for (int cur = best_id; cur >= 0; cur = parent[cur])
    {
        chain_ids.push_back(anchor_ids[cur]);
    }
    reverse(chain_ids.begin(), chain_ids.end());

    vector<const Anchor *> chain;
    chain.reserve(chain_ids.size());
    for (int anchor_id : chain_ids)
    {
        chain.push_back(&anchors[anchor_id]);
    }

    // summarize the chosen anchor chain into one candidate segment
    candidate.anchor_ids = chain_ids;
    candidate.q0 = chain.front()->q0;
    candidate.q1 = chain.back()->q1;
    candidate.t0 = chain.front()->t0;
    candidate.t1 = chain.back()->t1;
    candidate.exact_covered = union_query_coverage(chain);
    candidate.identity_lower = static_cast<double>(candidate.exact_covered) /
                               static_cast<double>(max(candidate.q_length(), candidate.t_length()));
    candidate.score = best_score - g_segment_penalty;
    if (candidate.orientation == Orientation::Forward)
    {
        candidate.r0 = candidate.t0;
        candidate.r1 = candidate.t1;
    }
    else
    {
        candidate.r0 = ref_len - 1 - candidate.t1;
        candidate.r1 = ref_len - 1 - candidate.t0;
    }
    return candidate;
}

// remove clearly dominated candidates
// O(candidate_count^2), but candidate_count is capped on purpose
vector<Candidate> filter_candidates(vector<Candidate> candidates)
{
    // first sort by query interval
    // this makes the domination scan more predictable
    sort(candidates.begin(), candidates.end(), [](const Candidate &candidate1, const Candidate &candidate2)
         {
        if (candidate1.q0 != candidate2.q0) {
            return candidate1.q0 < candidate2.q0;
        }
        if (candidate1.q1 != candidate2.q1) {
            return candidate1.q1 < candidate2.q1;
        }
        return candidate1.score > candidate2.score; });

    // bound candidate count before O(C^2) domination check
    if (static_cast<int>(candidates.size()) > g_max_candidates * 2)
    {
        candidates.resize(g_max_candidates * 2);
    }

    vector<Candidate> filtered;
    filtered.reserve(candidates.size());
    for (int i = 0; i < static_cast<int>(candidates.size()); ++i)
    {
        bool dominated = false;
        for (int j = 0; j < static_cast<int>(candidates.size()); ++j)
        {
            if (i == j)
            {
                continue;
            }
            const Candidate &candidate1 = candidates[i];
            const Candidate &candidate2 = candidates[j];
            if (candidate2.orientation == candidate1.orientation && candidate2.q0 <= candidate1.q0 &&
                candidate2.q1 >= candidate1.q1 &&
                candidate2.identity_lower >= candidate1.identity_lower &&
                candidate2.score >= candidate1.score + 20.0)
            {
                // candidate2 is clearly better while covering candidate1
                dominated = true;
                break;
            }
        }
        if (!dominated)
        {
            filtered.push_back(candidates[i]);
        }
    }

    sort(filtered.begin(), filtered.end(), [](const Candidate &candidate1, const Candidate &candidate2)
         {
        if (candidate1.score != candidate2.score) {
            return candidate1.score > candidate2.score;
        }
        return candidate1.q_length() > candidate2.q_length(); });
    if (static_cast<int>(filtered.size()) > g_max_candidates)
    {
        // keep the pool small before the final O(n^2) chain
        filtered.resize(g_max_candidates);
    }

    sort(filtered.begin(), filtered.end(), [](const Candidate &candidate1, const Candidate &candidate2)
         {
        if (candidate1.q0 != candidate2.q0) {
            return candidate1.q0 < candidate2.q0;
        }
        if (candidate1.q1 != candidate2.q1) {
            return candidate1.q1 < candidate2.q1;
        }
        return candidate1.score > candidate2.score; });
    return filtered;
}

vector<Candidate> generate_candidates(const vector<Cluster> &clusters, const vector<Anchor> &anchors, int ref_len)
{
    vector<Candidate> candidates;
    candidates.reserve(clusters.size());
    for (const Cluster &cluster : clusters)
    {
        Candidate candidate = build_candidate(cluster, anchors, ref_len);

        // these are coarse filters
        // they remove segments that are too short or too weak before the final chain
        if (candidate.score < g_min_candidate_score)
        {
            continue;
        }
        if (candidate.q_length() < g_min_segment_len)
        {
            continue;
        }
        if (candidate.identity_lower < g_min_identity_lower)
        {
            continue;
        }
        candidates.push_back(candidate);
    }
    return filter_candidates(candidates);
}

char transformed_ref_base(const string &ref, Orientation orientation, int t)
{
    // always read from the transformed coordinate system
    // this keeps forward and reverse code almost identical later
    if (orientation == Orientation::Forward)
    {
        return ref[t];
    }
    int ref_pos = static_cast<int>(ref.size()) - 1 - t;
    return complement(ref[ref_pos]);
}

// convert one coarse diagonal guess into a real segment
// O(segment_length * radius)
Candidate make_diag_candidate(Orientation orientation,
                              int q0,
                              int q1,
                              int diag_guess,
                              int support_hint,
                              const string &query,
                              const string &ref)
{
    Candidate candidate;
    candidate.orientation = orientation;
    candidate.q0 = q0;
    candidate.q1 = q1;

    // start from one coarse diagonal guess
    // then search a small local window around it
    int length = q1 - q0 + 1;
    int radius = min(20, max(4, length / 80));
    int best_diag = diag_guess;
    int best_same = -1;

    for (int delta = -radius; delta <= radius; ++delta)
    {
        int diag = diag_guess + delta;
        int t0 = q0 + diag;
        int t1 = q1 + diag;
        if (t0 < 0 || t1 >= static_cast<int>(ref.size()))
        {
            continue;
        }

        // same counts exact base matches on this diagonal
        int same = 0;
        for (int offset = 0; offset < length; ++offset)
        {
            if (query[q0 + offset] == transformed_ref_base(ref, orientation, t0 + offset))
            {
                ++same;
            }
        }
        if (same > best_same)
        {
            best_same = same;
            best_diag = diag;
        }
    }

    if (best_same < 0)
    {
        candidate.score = -1.0;
        return candidate;
    }

    candidate.t0 = q0 + best_diag;
    candidate.t1 = q1 + best_diag;
    candidate.exact_covered = best_same;
    candidate.identity_lower = static_cast<double>(best_same) / static_cast<double>(length);
    candidate.score =
        static_cast<double>(best_same) + 0.5 * static_cast<double>(support_hint) - 0.5 * g_segment_penalty;
    if (orientation == Orientation::Forward)
    {
        candidate.r0 = candidate.t0;
        candidate.r1 = candidate.t1;
    }
    else
    {
        candidate.r0 = static_cast<int>(ref.size()) - 1 - candidate.t1;
        candidate.r1 = static_cast<int>(ref.size()) - 1 - candidate.t0;
    }
    return candidate;
}

// block dp stage
// each fixed-size query block keeps only a few high-support diagonals
// then a tiny dp links neighboring blocks
// this is the simplified version of the segmented dp idea we discussed
// O(block_count * block_seeding_work + block_count * state_count^2)
vector<vector<BlockState>> build_block_state_lists(const string &query, const string &ref)
{
    // build both forward and reverse indices once
    // then each query block reuses them
    string ref_rc = reverse_complement(ref);
    KmerIndex forward_index = build_kmer_index(ref);
    KmerIndex reverse_index = build_kmer_index(ref_rc);

    vector<vector<BlockState>> block_lists;
    for (int q0 = 0; q0 < static_cast<int>(query.size()); q0 += g_block_size)
    {
        int q1 = min(q0 + g_block_size - 1, static_cast<int>(query.size()) - 1);
        unordered_map<int, int> forward_counts;
        unordered_map<int, int> reverse_counts;

        // count how many seeds support each diagonal inside this block
        for (int q = q0; q + g_k - 1 <= q1; ++q)
        {
            uint64_t code = encode_kmer(query, q, g_k);

            auto forward_it = forward_index.find(code);
            if (forward_it != forward_index.end())
            {
                for (int ref_pos : forward_it->second)
                {
                    ++forward_counts[ref_pos - q];
                }
            }

            auto reverse_it = reverse_index.find(code);
            if (reverse_it != reverse_index.end())
            {
                for (int ref_pos : reverse_it->second)
                {
                    ++reverse_counts[ref_pos - q];
                }
            }
        }

        vector<BlockState> states;
        states.reserve(g_block_top_k * 2);

        auto append_states = [&](const unordered_map<int, int> &counts, Orientation orientation)
        {
            // turn the hash table into a sortable list
            vector<pair<int, int>> diag_support_list;
            diag_support_list.reserve(counts.size());
            for (const auto &diag_support : counts)
            {
                if (diag_support.second >= g_block_support_floor)
                {
                    diag_support_list.push_back(diag_support);
                }
            }

            sort(diag_support_list.begin(), diag_support_list.end(),
                 [](const pair<int, int> &diag_support1, const pair<int, int> &diag_support2)
                 {
                     if (diag_support1.second != diag_support2.second)
                     {
                         return diag_support1.second > diag_support2.second;
                     }
                     return diag_support1.first < diag_support2.first;
                 });

            int selected = 0;
            for (const auto &diag_support : diag_support_list)
            {
                int diag = diag_support.first;
                int support = diag_support.second;
                bool too_close = false;

                // nearby diagonals usually describe the same local block
                // so keep only one representative
                for (const BlockState &state : states)
                {
                    if (state.orientation == orientation && abs(state.diag - diag) <= 3)
                    {
                        too_close = true;
                        break;
                    }
                }
                if (too_close)
                {
                    continue;
                }
                states.push_back({orientation, q0, q1, diag, support});
                ++selected;
                if (selected >= g_block_top_k)
                {
                    break;
                }
            }
        };

        append_states(forward_counts, Orientation::Forward);
        append_states(reverse_counts, Orientation::Reverse);
        sort(states.begin(), states.end(), [](const BlockState &state1, const BlockState &state2)
             {
            if (state1.support != state2.support) {
                return state1.support > state2.support;
            }
            return state1.diag < state2.diag; });
        if (static_cast<int>(states.size()) > g_block_top_k)
        {
            states.resize(g_block_top_k);
        }
        block_lists.push_back(states);
    }
    return block_lists;
}

vector<Candidate> generate_block_dp_candidates(const string &query, const string &ref)
{
    // this function is only called for query1
    // query2 does not use this patch at all
    vector<vector<BlockState>> block_lists = build_block_state_lists(query, ref);
    if (block_lists.empty())
    {
        return {};
    }

    vector<vector<BlockState>> states(block_lists.size());
    for (int block_id = 0; block_id < static_cast<int>(block_lists.size()); ++block_id)
    {
        // state 0 means "skip this block"
        // later states are real diagonals collected from seeds
        int q0 = block_lists[block_id].empty() ? block_id * g_block_size : block_lists[block_id][0].q0;
        int q1 = block_lists[block_id].empty()
                     ? min((block_id + 1) * g_block_size - 1, static_cast<int>(query.size()) - 1)
                     : block_lists[block_id][0].q1;
        states[block_id].push_back({Orientation::Forward, q0, q1, 0, 0});
        for (const BlockState &state : block_lists[block_id])
        {
            states[block_id].push_back(state);
        }
    }

    vector<vector<double>> dp(states.size());
    vector<vector<int>> parent(states.size());
    for (int block_id = 0; block_id < static_cast<int>(states.size()); ++block_id)
    {
        dp[block_id].assign(states[block_id].size(), -numeric_limits<double>::infinity());
        parent[block_id].assign(states[block_id].size(), -1);

        // run a tiny dp from left block to right block
        for (int state_id = 0; state_id < static_cast<int>(states[block_id].size()); ++state_id)
        {
            const BlockState &state2 = states[block_id][state_id];
            bool is_none = state2.support == 0;
            double base = is_none ? 0.0 : static_cast<double>(state2.support) * 8.0 - 12.0;

            if (block_id == 0)
            {
                dp[block_id][state_id] = base;
                continue;
            }

            for (int prev_state_id = 0; prev_state_id < static_cast<int>(states[block_id - 1].size());
                 ++prev_state_id)
            {
                const BlockState &state1 = states[block_id - 1][prev_state_id];
                bool prev_none = state1.support == 0;
                double penalty = 0.0;

                if (is_none)
                {
                    penalty = 0.0;
                }
                else if (prev_none)
                {
                    // opening a new block run costs something
                    penalty = static_cast<double>(g_block_open_penalty);
                }
                else if (state1.orientation == state2.orientation)
                {
                    int diag_diff = abs(state1.diag - state2.diag);
                    penalty = diag_diff <= g_block_diag_tol ? static_cast<double>(diag_diff) * 2.0
                                                            : static_cast<double>(g_block_open_penalty) +
                                                                  static_cast<double>(diag_diff) * 3.0;
                }
                else
                {
                    penalty = static_cast<double>(g_block_flip_penalty + abs(state1.diag - state2.diag));
                }

                double score = dp[block_id - 1][prev_state_id] + base - penalty;
                if (score > dp[block_id][state_id])
                {
                    dp[block_id][state_id] = score;
                    parent[block_id][state_id] = prev_state_id;
                }
            }
        }
    }

    int best_state_id = 0;
    for (int state_id = 1; state_id < static_cast<int>(states.back().size()); ++state_id)
    {
        if (dp.back()[state_id] > dp.back()[best_state_id])
        {
            best_state_id = state_id;
        }
    }

    // recover the best block path from right to left
    vector<BlockState> path(states.size());
    int current_state_id = best_state_id;
    for (int block_id = static_cast<int>(states.size()) - 1; block_id >= 0; --block_id)
    {
        path[block_id] = states[block_id][current_state_id];
        if (block_id == 0)
        {
            break;
        }
        current_state_id = parent[block_id][current_state_id];
        if (current_state_id < 0)
        {
            for (int left_block_id = block_id - 1; left_block_id >= 0; --left_block_id)
            {
                path[left_block_id] = states[left_block_id][0];
            }
            break;
        }
    }

    vector<Candidate> candidates;
    candidates.reserve(block_lists.size() * 3U);

    // first create short direct candidates from especially strong block states
    for (const auto &block : block_lists)
    {
        for (const BlockState &state : block)
        {
            if (state.support < g_block_strong_support)
            {
                continue;
            }
            Candidate candidate =
                make_diag_candidate(state.orientation, state.q0, state.q1, state.diag, state.support, query, ref);
            if (candidate.score >= g_min_candidate_score && candidate.identity_lower >= g_min_identity_lower)
            {
                candidates.push_back(candidate);
            }
        }
    }

    bool has_group = false;
    Orientation group_orientation = Orientation::Forward;
    int group_q0 = 0;
    int group_q1 = 0;
    int group_diag_sum = 0;
    int group_support_sum = 0;
    int group_block_count = 0;

    auto flush_group = [&]()
    {
        if (!has_group)
        {
            return;
        }

        // merge one consecutive block run into one larger candidate
        int diag_guess = static_cast<int>(round(static_cast<double>(group_diag_sum) /
                                                static_cast<double>(max(1, group_block_count))));
        Candidate candidate = make_diag_candidate(group_orientation,
                                                  group_q0,
                                                  group_q1,
                                                  diag_guess,
                                                  group_support_sum,
                                                  query,
                                                  ref);
        if (candidate.score >= g_min_candidate_score && candidate.q_length() >= g_min_segment_len &&
            candidate.identity_lower >= g_min_identity_lower)
        {
            candidates.push_back(candidate);
        }
        has_group = false;
        group_diag_sum = 0;
        group_support_sum = 0;
        group_block_count = 0;
    };

    for (const BlockState &state : path)
    {
        if (state.support == 0)
        {
            flush_group();
            continue;
        }

        // either extend the current run or start a new run
        if (!has_group)
        {
            has_group = true;
            group_orientation = state.orientation;
            group_q0 = state.q0;
            group_q1 = state.q1;
            group_diag_sum = state.diag;
            group_support_sum = state.support;
            group_block_count = 1;
            continue;
        }

        int current_diag = static_cast<int>(round(static_cast<double>(group_diag_sum) /
                                                  static_cast<double>(max(1, group_block_count))));
        if (group_orientation == state.orientation && state.q0 == group_q1 + 1 &&
            abs(state.diag - current_diag) <= g_block_diag_tol)
        {
            group_q1 = state.q1;
            group_diag_sum += state.diag;
            group_support_sum += state.support;
            ++group_block_count;
            continue;
        }

        flush_group();
        has_group = true;
        group_orientation = state.orientation;
        group_q0 = state.q0;
        group_q1 = state.q1;
        group_diag_sum = state.diag;
        group_support_sum = state.support;
        group_block_count = 1;
    }
    flush_group();

    return candidates;
}

// final candidate chain
// this dp only enforces increasing query order and penalizes overlap
// O(candidate_count^2)
vector<Segment> select_candidate_chain(const vector<Candidate> &candidates)
{
    if (candidates.empty())
    {
        return {};
    }

    // this is the final global dp
    // it picks a query-ordered list of candidates and penalizes overlap
    int n = static_cast<int>(candidates.size());
    vector<double> dp(n, 0.0);
    vector<int> parent(n, -1);
    int best_id = 0;
    double best_score = -numeric_limits<double>::infinity();

    for (int i = 0; i < n; ++i)
    {
        dp[i] = candidates[i].score;
        // limit lookback to bound complexity to O(C * constant)
        int start_j = max(0, i - 64);
        for (int j = start_j; j < i; ++j)
        {
            if (candidates[j].q0 >= candidates[i].q0)
            {
                continue;
            }
            int overlap = max(0, candidates[j].q1 - candidates[i].q0 + 1);
            double score =
                dp[j] + candidates[i].score - g_global_overlap_penalty * static_cast<double>(overlap);
            if (score > dp[i])
            {
                dp[i] = score;
                parent[i] = j;
            }
        }
        if (dp[i] > best_score)
        {
            best_score = dp[i];
            best_id = i;
        }
    }

    vector<Segment> segments;
    for (int cur = best_id; cur >= 0; cur = parent[cur])
    {
        const Candidate &candidate = candidates[cur];
        segments.push_back({candidate.orientation,
                            candidate.q0,
                            candidate.q1,
                            candidate.t0,
                            candidate.t1,
                            candidate.r0,
                            candidate.r1,
                            candidate.score});
    }
    reverse(segments.begin(), segments.end());
    return segments;
}

void update_reference_bounds(Segment &segment, int ref_len)
{
    // keep both original reference coordinates and transformed coordinates in sync
    if (segment.orientation == Orientation::Forward)
    {
        segment.r0 = segment.t0;
        segment.r1 = segment.t1;
    }
    else
    {
        segment.r0 = ref_len - 1 - segment.t1;
        segment.r1 = ref_len - 1 - segment.t0;
    }
}

// local cleanup
// these steps directly target the grading rule that dislikes overlap, short segments and high error rate

void refine_segment_diag(Segment &segment, const string &query, const string &ref, int radius)
{
    // search a few nearby diagonals around the current segment
    // this often removes small coordinate offsets left by coarse chaining
    int base_diag = segment.t0 - segment.q0;
    int length = segment.q_length();
    int best_diag = base_diag;
    int best_same = -1;

    for (int delta = -radius; delta <= radius; ++delta)
    {
        int diag = base_diag + delta;
        int t0 = segment.q0 + diag;
        int t1 = segment.q1 + diag;
        if (t0 < 0 || t1 >= static_cast<int>(ref.size()))
        {
            continue;
        }

        int same = 0;
        for (int offset = 0; offset < length; ++offset)
        {
            if (query[segment.q0 + offset] == transformed_ref_base(ref, segment.orientation, t0 + offset))
            {
                ++same;
            }
        }
        if (same > best_same)
        {
            best_same = same;
            best_diag = diag;
        }
    }

    segment.t0 = segment.q0 + best_diag;
    segment.t1 = segment.q1 + best_diag;
    update_reference_bounds(segment, static_cast<int>(ref.size()));
}

void refine_segments(vector<Segment> &segments, const string &query, const string &ref)
{
    // refine each segment independently
    for (Segment &segment : segments)
    {
        refine_segment_diag(segment, query, ref, g_refine_radius);
    }
}

int count_segment_matches(const Segment &segment, const string &query, const string &ref, int diag)
{
    // helper for long-segment splitting
    // count exact matches if this segment is forced onto one diagonal
    int t0 = segment.q0 + diag;
    int t1 = segment.q1 + diag;
    if (t0 < 0 || t1 >= static_cast<int>(ref.size()))
    {
        return -1;
    }

    int same = 0;
    for (int offset = 0; offset < segment.q_length(); ++offset)
    {
        if (query[segment.q0 + offset] == transformed_ref_base(ref, segment.orientation, t0 + offset))
        {
            ++same;
        }
    }
    return same;
}

// long reverse segments in query2 may hide two nearby diagonals
// this scan is only attempted on very long segments
//  O(segment_length)
vector<Segment> split_segment_by_local_diag(const Segment &segment, const string &query, const string &ref)
{
    if (segment.q_length() < 4000)
    {
        return {segment};
    }

    // profile the long segment with small windows
    // each window asks which nearby diagonal fits best
    int base_diag = segment.t0 - segment.q0;
    int window = segment.q_length() > 12000 ? 256 : 160;
    int radius = 3;

    struct WindowDiag
    {
        int q0 = 0;
        int q1 = 0;
        int best_diag = 0;
        int best_same = 0;
    };

    vector<WindowDiag> profile;
    for (int q0 = segment.q0; q0 <= segment.q1; q0 += window)
    {
        int q1 = min(q0 + window - 1, segment.q1);
        Segment probe = segment;
        probe.q0 = q0;
        probe.q1 = q1;

        int best_diag = base_diag;
        int best_same = -1;
        for (int delta = -radius; delta <= radius; ++delta)
        {
            int diag = base_diag + delta;
            int same = count_segment_matches(probe, query, ref, diag);
            if (same > best_same)
            {
                best_same = same;
                best_diag = diag;
            }
        }
        profile.push_back({q0, q1, best_diag, best_same});
    }

    if (profile.size() < 6U)
    {
        return {segment};
    }

    struct Run
    {
        int begin = 0;
        int end = 0;
        int diag = 0;
    };

    vector<Run> runs;
    runs.push_back({0, 0, profile[0].best_diag});
    for (int i = 1; i < static_cast<int>(profile.size()); ++i)
    {
        if (profile[i].best_diag == runs.back().diag)
        {
            runs.back().end = i;
        }
        else
        {
            runs.push_back({i, i, profile[i].best_diag});
        }
    }

    int best_run_id = -1;
    int best_strength = 0;
    for (int i = 0; i + 1 < static_cast<int>(runs.size()); ++i)
    {
        int left_windows = runs[i].end - runs[i].begin + 1;
        int right_windows = runs[i + 1].end - runs[i + 1].begin + 1;
        int diag_diff = abs(runs[i].diag - runs[i + 1].diag);
        if (left_windows < 3 || right_windows < 3 || diag_diff == 0)
        {
            continue;
        }
        int strength = min(left_windows, right_windows) * diag_diff;
        if (strength > best_strength)
        {
            best_strength = strength;
            best_run_id = i;
        }
    }

    if (best_run_id < 0)
    {
        return {segment};
    }

    // now search the exact split point around the run boundary
    int left_diag = runs[best_run_id].diag;
    int right_diag = runs[best_run_id + 1].diag;
    int split_q = profile[runs[best_run_id + 1].begin].q0 - 1;
    int best_split_q = split_q;
    int best_gain = numeric_limits<int>::min();
    int search_lo = max(segment.q0 + window, split_q - window);
    int search_hi = min(segment.q1 - window, split_q + window);
    int original_same = count_segment_matches(segment, query, ref, base_diag);

    for (int q = search_lo; q <= search_hi; ++q)
    {
        Segment left = segment;
        Segment right = segment;
        left.q1 = q;
        right.q0 = q + 1;
        if (left.q_length() < window || right.q_length() < window)
        {
            continue;
        }

        int same_left = count_segment_matches(left, query, ref, left_diag);
        int same_right = count_segment_matches(right, query, ref, right_diag);
        if (same_left < 0 || same_right < 0)
        {
            continue;
        }

        int gain = same_left + same_right - original_same;
        if (gain > best_gain)
        {
            best_gain = gain;
            best_split_q = q;
        }
    }

    if (best_gain < 32)
    {
        return {segment};
    }

    Segment left = segment;
    Segment right = segment;
    left.q1 = best_split_q;
    right.q0 = best_split_q + 1;
    left.t0 = left.q0 + left_diag;
    left.t1 = left.q1 + left_diag;
    right.t0 = right.q0 + right_diag;
    right.t1 = right.q1 + right_diag;
    update_reference_bounds(left, static_cast<int>(ref.size()));
    update_reference_bounds(right, static_cast<int>(ref.size()));
    return {left, right};
}

vector<Segment> split_long_segments_by_diag(const vector<Segment> &segments, const string &query, const string &ref)
{
    vector<Segment> out;
    out.reserve(segments.size() + 2U);

    // most segments stay unchanged
    // only very long ones may split into two pieces
    for (const Segment &segment : segments)
    {
        vector<Segment> pieces = split_segment_by_local_diag(segment, query, ref);
        out.insert(out.end(), pieces.begin(), pieces.end());
    }
    return out;
}

void trim_overlaps(vector<Segment> &segments, int ref_len)
{
    if (segments.empty())
    {
        return;
    }

    // force query intervals to become strictly increasing
    // when two segments overlap on query, trim half from each side
    for (int i = 0; i + 1 < static_cast<int>(segments.size()); ++i)
    {
        int overlap = segments[i].q1 - segments[i + 1].q0 + 1;
        if (overlap <= 0)
        {
            continue;
        }

        int trim_right = overlap / 2;
        int trim_left = overlap - trim_right;

        segments[i].q1 -= trim_right;
        segments[i].t1 -= trim_right;
        update_reference_bounds(segments[i], ref_len);

        segments[i + 1].q0 += trim_left;
        segments[i + 1].t0 += trim_left;
        update_reference_bounds(segments[i + 1], ref_len);
    }

    // remove_if moves kept items to the front and returns the new logical end
    // erase then really deletes the tail
    segments.erase(remove_if(segments.begin(),
                             segments.end(),
                             [](const Segment &segment)
                             {
                                 return segment.q_length() < g_min_segment_len ||
                                        segment.t_length() < g_min_segment_len;
                             }),
                   segments.end());
}

string oriented_ref_subseq(const string &ref, Orientation orientation, int t0, int t1)
{
    // read one short reference substring in the same orientation as the segment
    if (t0 > t1)
    {
        return "";
    }
    if (orientation == Orientation::Forward)
    {
        return ref.substr(static_cast<size_t>(t0), static_cast<size_t>(t1 - t0 + 1));
    }

    string out;
    out.reserve(static_cast<size_t>(t1 - t0 + 1));
    for (int t = t0; t <= t1; ++t)
    {
        int ref_pos = static_cast<int>(ref.size()) - 1 - t;
        out.push_back(complement(ref[ref_pos]));
    }
    return out;
}

// standard wagner-fischer edit distance with two rolling rows
// reference for the classic dp formulation
// https://en.wikipedia.org/wiki/Levenshtein_distance
// O(n * m)
int edit_distance(const string &s1, const string &s2)
{
    size_t n = s1.size();
    size_t m = s2.size();
    vector<int> prev(m + 1U, 0);
    vector<int> cur(m + 1U, 0);

    for (size_t j = 0; j <= m; ++j)
    {
        prev[j] = static_cast<int>(j);
    }
    for (size_t i = 1; i <= n; ++i)
    {
        cur[0] = static_cast<int>(i);
        for (size_t j = 1; j <= m; ++j)
        {
            int cost = s1[i - 1] == s2[j - 1] ? 0 : 1;
            cur[j] = min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost});
        }
        swap(prev, cur);
    }
    return prev[m];
}

bool should_merge(const Segment &segment1, const Segment &segment2, const string &query, const string &ref)
{
    // merge is conservative
    // both segments must lie on the same transformed diagonal
    if (segment1.orientation != segment2.orientation)
    {
        return false;
    }
    if ((segment1.t0 - segment1.q0) != (segment2.t0 - segment2.q0))
    {
        return false;
    }

    int q_gap = segment2.q0 - segment1.q1 - 1;
    int t_gap = segment2.t0 - segment1.t1 - 1;
    if (q_gap < -g_overlap_tol || t_gap < -g_overlap_tol)
    {
        return false;
    }
    if (abs(q_gap - t_gap) > g_merge_gap_diff)
    {
        return false;
    }
    if (q_gap < 0 || t_gap < 0)
    {
        return true;
    }
    if (q_gap > g_merge_query_gap || t_gap > g_merge_ref_gap)
    {
        return false;
    }

    string query_gap =
        q_gap > 0 ? query.substr(static_cast<size_t>(segment1.q1 + 1), static_cast<size_t>(q_gap)) : "";
    string ref_gap = oriented_ref_subseq(ref, segment1.orientation, segment1.t1 + 1, segment2.t0 - 1);

    // use edit distance on the small gap region
    // if the gap is consistent enough, merging is safe
    int distance = edit_distance(query_gap, ref_gap);
    int align_len = max(static_cast<int>(query_gap.size()), static_cast<int>(ref_gap.size()));
    if (align_len == 0)
    {
        return true;
    }

    double identity = 1.0 - static_cast<double>(distance) / static_cast<double>(align_len);
    return identity >= g_merge_min_identity;
}

vector<Segment> merge_adjacent(vector<Segment> segments, const string &query, const string &ref)
{
    if (segments.empty())
    {
        return {};
    }

    // process from left to right on query
    sort(segments.begin(), segments.end(), [](const Segment &segment1, const Segment &segment2)
         {
        if (segment1.q0 != segment2.q0) {
            return segment1.q0 < segment2.q0;
        }
        return segment1.q1 < segment2.q1; });

    vector<Segment> merged;
    merged.reserve(segments.size());
    Segment current = segments.front();
    for (int i = 1; i < static_cast<int>(segments.size()); ++i)
    {
        if (should_merge(current, segments[i], query, ref))
        {
            // same diagonal and compatible gap
            // extend the current segment
            current.q1 = max(current.q1, segments[i].q1);
            current.t1 = max(current.t1, segments[i].t1);
            current.score += segments[i].score;
            update_reference_bounds(current, static_cast<int>(ref.size()));
            continue;
        }
        merged.push_back(current);
        current = segments[i];
    }
    merged.push_back(current);
    return merged;
}

vector<Segment> cleanup_segments(vector<Segment> segments, const string &query, const string &ref)
{
    // trim first
    // then merge if possible
    // then trim again because merge may create new small overlaps
    trim_overlaps(segments, static_cast<int>(ref.size()));
    segments = merge_adjacent(segments, query, ref);
    trim_overlaps(segments, static_cast<int>(ref.size()));
    return segments;
}

vector<Candidate> generate_main_candidates(const string &query, const string &ref)
{
    // this is the plain seed-chain candidate generator
    // both query1 and query2 start from here
    KmerIndex index = build_kmer_index(ref);
    vector<Seed> seeds = generate_seeds(query, index);
    vector<Anchor> anchors = extract_anchors(seeds, query, ref);
    vector<Cluster> clusters = cluster_anchors(anchors);
    return generate_candidates(clusters, anchors, static_cast<int>(ref.size()));
}

vector<Segment> finish_common_pipeline(vector<Candidate> candidates, const string &query, const string &ref)
{
    // after all candidate sources are ready
    // the rest of the work is the same
    candidates = filter_candidates(candidates);
    vector<Segment> segments = select_candidate_chain(candidates);
    segments = cleanup_segments(segments, query, ref);
    refine_segments(segments, query, ref);
    segments = cleanup_segments(segments, query, ref);
    return segments;
}

vector<Segment> solve_query1(const string &query, const string &ref)
{
    // query1 uses the query1 preset
    // and adds the block-dp patch before final chaining
    set_query1_params();

    vector<Candidate> candidates = generate_main_candidates(query, ref);
    vector<Candidate> block_candidates = generate_block_dp_candidates(query, ref);
    candidates.insert(candidates.end(), block_candidates.begin(), block_candidates.end());
    return finish_common_pipeline(candidates, query, ref);
}

vector<Segment> solve_query2(const string &query, const string &ref)
{
    // query2 uses the query2 preset
    // it does not use block dp
    // but it does use the long reverse-segment split
    set_query2_params();

    vector<Candidate> candidates = generate_main_candidates(query, ref);
    vector<Segment> segments = finish_common_pipeline(candidates, query, ref);

    // query2 may still hide one diagonal switch inside a huge reverse segment
    segments = split_long_segments_by_diag(segments, query, ref);
    segments = cleanup_segments(segments, query, ref);
    refine_segments(segments, query, ref);
    segments = cleanup_segments(segments, query, ref);
    return segments;
}

string format_segments(const vector<Segment> &segments)
{
    ostringstream out;
    out << "[";
    for (int i = 0; i < static_cast<int>(segments.size()); ++i)
    {
        if (i > 0)
        {
            out << ",";
        }
        out << "(" << segments[i].q0 << "," << segments[i].q1 << "," << segments[i].r0 << ","
            << segments[i].r1 << ")";
    }
    out << "]";
    return out.str();
}

void write_string(const string &path, const string &content)
{
    ofstream out(path);
    out << content;
}

int main()
{
    map<string, string> sequences = read_fasta();
    filesystem::create_directories(g_results_dir);

    const string &query1 = sequences["query1"];
    const string &ref1 = sequences["ref1"];

    //query1
    vector<Segment> query1_segments = solve_query1(query1, ref1);
    string query1_answer = format_segments(query1_segments);
    write_string(g_results_dir + "/query1.txt", query1_answer + "\n");

    const string &query2 = sequences["query2"];
    const string &ref2 = sequences["ref2"];

    //query2
    vector<Segment> query2_segments = solve_query2(query2, ref2);
    string query2_answer = format_segments(query2_segments);
    write_string(g_results_dir + "/query2.txt", query2_answer + "\n");

    cout << "query1\t" << query1_answer << "\n";
    cout << "query2\t" << query2_answer << "\n";
    return 0;

}