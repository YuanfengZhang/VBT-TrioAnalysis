#ifndef VBT_MISSING_OVERLAP_H
#define VBT_MISSING_OVERLAP_H
#include <algorithm>
#include <limits>
#include <vector>

namespace mendelian { namespace xy {
// Coordinates are known after Eligibility, but source membership can grow in
// traversal order. A Fenwick prefix maximum answers the old strict predicate:
// max(end for starts < query.end) > query.start. Equal starts share one slot.
class MissingOverlap {
    std::vector<int> starts, ends;
public:
    void reserveStart(int start) { starts.push_back(start); }
    void prepare() {
        std::sort(starts.begin(), starts.end());
        starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
        ends.assign(starts.size()+1, std::numeric_limits<int>::min());
    }
    void insert(int start, int end) {
        size_t i = std::lower_bound(starts.begin(), starts.end(), start)-starts.begin()+1;
        for (; i<ends.size(); i+=i&-i) ends[i]=std::max(ends[i], end);
    }
    bool overlaps(int start, int end) const {
        size_t i = std::lower_bound(starts.begin(), starts.end(), end)-starts.begin();
        for (; i; i-=i&-i) if (ends[i]>start) return true;
        return false;
    }
};
}}
#endif
