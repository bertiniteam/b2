//This file is part of Bertini 2.
//
//bertini2/nag_algorithms/common/indices_by_label.hpp is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//bertini2/nag_algorithms/common/indices_by_label.hpp is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with bertini2/nag_algorithms/common/indices_by_label.hpp.  If not, see <http://www.gnu.org/licenses/>.
//
// silviana amethyst, university of wisconsin-eau claire

/**
 \file bertini2/nag_algorithms/common/indices_by_label.hpp

 \brief The indices of a set of paths or points gathered by a label, so that a loop over pairs walks
 only the pairs of one label.

 The midpath check and the grouping of same endpoints compare pairs of paths that have the same label
 (the homotopy a path was tracked along, the target a point belongs to).  Skipping a pair of different
 labels only after reaching it still walks N(N-1)/2 pairs: 5e11 for a million paths with a label each,
 to compare none.  Gathered first, the pairs walked are those within each label.
*/

#ifndef BERTINI_NAG_ALGORITHMS_INDICES_BY_LABEL_HPP
#define BERTINI_NAG_ALGORITHMS_INDICES_BY_LABEL_HPP

#include <cstddef>
#include <unordered_map>
#include <vector>

namespace bertini {
namespace algorithm {

/**
 \class IndicesByLabel

 \brief The indices 0, ..., N-1 gathered by their labels, each label's indices in ascending order.

 A loop that goes through every index ii in ascending order and, for each, through the later indices
 with ii's label in ascending order (ForEachLaterIndexWithTheSameLabel) meets the pairs of one label in
 exactly the order of the double loop over all pairs, first index ascending and then second ascending,
 that skips the pairs of different labels.  So whatever such a loop finds, it finds in the same order.
*/
class IndicesByLabel
{
public:
    /**
    \brief Gather the indices by label.

    \param count The number of indices, N.
    \param label_of_index For each index, its label, as any number; empty when every index has one
    label.  Otherwise it has N entries.
    */
    IndicesByLabel(std::size_t count, std::vector<std::size_t> const& label_of_index)
        : group_of_index_(count, 0), place_in_group_(count, 0)
    {
        if (label_of_index.empty())
        {
            groups_.emplace_back(count);
            for (std::size_t ii = 0; ii < count; ++ii)
            {
                groups_[0][ii] = ii;
                place_in_group_[ii] = ii;
            }
            return;
        }

        std::unordered_map<std::size_t, std::size_t> group_of_label;
        for (std::size_t ii = 0; ii < count; ++ii)
        {
            auto const found = group_of_label.emplace(label_of_index[ii], groups_.size());
            if (found.second)
                groups_.emplace_back();
            auto const group = found.first->second;
            group_of_index_[ii] = group;
            place_in_group_[ii] = groups_[group].size();
            groups_[group].push_back(ii);
        }
    }

    /**
    \brief Call a function with each index after \p index that has its label, in ascending order.

    \tparam F A callable taking an index.
    \param index The index whose later companions are wanted.
    \param f Called once with each of them.
    */
    template<typename F>
    void ForEachLaterIndexWithTheSameLabel(std::size_t index, F&& f) const
    {
        auto const& group = groups_[group_of_index_[index]];
        for (std::size_t place = place_in_group_[index] + 1; place < group.size(); ++place)
            f(group[place]);
    }

private:
    std::vector<std::vector<std::size_t>> groups_;  ///< For each label, its indices in ascending order.
    std::vector<std::size_t> group_of_index_;       ///< For each index, the group of its label.
    std::vector<std::size_t> place_in_group_;       ///< For each index, its place in its group.
};

} // namespace algorithm
} // namespace bertini

#endif
