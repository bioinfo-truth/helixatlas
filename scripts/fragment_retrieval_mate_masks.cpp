// Read the existing PE150 packed column. Mask bits are measured R1 and R2 contacts.
#define HX_LIBRARY
#include "fragment_whole_index.cpp"

extern "C" int hx_cloud_mate_masks(const char* column_path, const char** queries,
                                    size_t n_queries, const uint32_t* groups, size_t n_groups,
                                    unsigned char* masks) {
    try {
        constexpr size_t k = 38;
        Column<unsigned char> sequences(column_path);
        if (sequences.size() % (2 * PACK))
            throw std::runtime_error("Incomplete PE150 sequence column");
        vector<string> orientations;
        orientations.reserve(2 * n_queries);
        for (size_t i = 0; i < n_queries; ++i) {
            string forward(queries[i]), reverse;
            reverse.reserve(forward.size());
            for (auto it = forward.rbegin(); it != forward.rend(); ++it) {
                int code = base(*it);
                reverse.push_back(code < 0 ? 'N' : "TGCA"[code]);
            }
            orientations.push_back(std::move(forward));
            orientations.push_back(std::move(reverse));
        }
        std::unordered_set<std::string_view> words;
        for (const string& sequence : orientations) {
            size_t valid = 0;
            for (size_t i = 0; i < sequence.size(); ++i) {
                valid = base(sequence[i]) < 0 ? 0 : valid + 1;
                if (valid >= k) words.emplace(sequence.data() + i + 1 - k, k);
            }
        }
        for (size_t i = 0; i < n_groups; ++i) {
            size_t g = groups[i];
            if (g >= sequences.size() / (2 * PACK))
                throw std::runtime_error("Sequence group outside column");
            unsigned char mask = 0;
            for (size_t mate = 0; mate < 2; ++mate) {
                char raw[L];
                unpack(sequences.data() + (2 * g + mate) * PACK, raw);
                for (size_t pos = 0; pos + k <= L; ++pos) {
                    if (words.count(std::string_view(raw + pos, k))) {
                        mask |= 1 << mate;
                        break;
                    }
                }
            }
            if (!mask) throw std::runtime_error("Input group has no matching query word");
            masks[i] = mask;
        }
        return 0;
    } catch (const std::exception& e) {
        last_error = e.what();
        return -1;
    }
}
