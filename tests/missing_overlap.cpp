#include "CMissingOverlap.h"
#include <cassert>
#include <climits>
#include <random>
#include <utility>
#include <vector>

int main() {
    mendelian::xy::MissingOverlap index;
    std::mt19937 rng(28519);
    std::vector<std::pair<int,int>> spans{{0,2},{2,4},{2,9},{INT_MAX-1,INT_MAX}};
    for (int i=0;i<500;++i) { int s=int(rng()%400); spans.emplace_back(s,s+1+int(rng()%35)); }
    for (auto r:spans) index.reserveStart(r.first);
    index.prepare();
    assert(!index.overlaps(0,1));
    index.insert(0,2);
    assert(!index.overlaps(2,4));
    // A newly missing incomplete source must immediately propagate to the next query.
    assert(index.overlaps(1,3)); index.insert(2,4); assert(index.overlaps(3,5));
    for (size_t i=0;i<spans.size();++i) {
        index.insert(spans[i].first,spans[i].second);
        for (int j=0;j<30;++j) {
            int s=int(rng()%450), end=s+1+int(rng()%15); bool hit=false;
            for (size_t k=0;k<=i;++k) hit |= s<spans[k].second && spans[k].first<end;
            hit |= s<4 && 2<end;
            assert(hit==index.overlaps(s,end));
        }
    }
    assert(index.overlaps(INT_MAX-1,INT_MAX));
}
