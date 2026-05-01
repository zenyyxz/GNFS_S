#ifndef FILTER_H
#define FILTER_H

#include "siever.h"
#include <map>

namespace gnfs {

class Filter {
public:
    static std::vector<std::vector<size_t>> build_matrix(const std::vector<Relation>& relations, size_t num_rational_fb, size_t num_algebraic_fb);
};

} // namespace gnfs

#endif // FILTER_H
