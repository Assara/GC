#pragma once
#include "IO/Error.hpp"
#include "LinearProbeSet.hpp"
#include <algorithm>
#include <functional>
#include <memory>
#include <vector>

namespace linear_probe_detail {
template <class K> std::size_t key_hash(const K &key) noexcept {
    if constexpr (requires {
                      key.first;
                      key.second;
                  })
        return key_hash(key.first) ^
               (key_hash(key.second) + 0x9e3779b9 + (key_hash(key.first) << 6));
    else if constexpr (requires {
                           key.begin();
                           key.end();
                       }) {
        std::size_t hash = 0;
        for (const auto &value : key)
            hash = hash * 131 + key_hash(value);
        return hash;
    } else
        return std::hash<K>{}(key);
}
} // namespace linear_probe_detail

// Stable owned values, indexed by the existing linear-probe set. A small sorted
// pointer index preserves deterministic stage/group iteration without tree nodes.
template <class Key, class Value> class linear_probe_table {
    using Pair = std::pair<const Key, Value>;
    struct Entry {
        const Pair *pair = nullptr;
        bool empty() const noexcept { return !pair; }
        std::size_t hash() const noexcept { return linear_probe_detail::key_hash(pair->first); }
        bool operator==(const Entry &other) const noexcept {
            return pair->first == other.pair->first;
        }
    };
    linear_probe_set<Entry> index_;
    std::vector<std::unique_ptr<Pair>> values_;

  public:
    template <bool Const> struct basic_iterator {
        using Base = typename std::vector<std::unique_ptr<Pair>>::const_iterator;
        Base position;
        using Reference = std::conditional_t<Const, const Pair &, Pair &>;
        using Pointer = std::conditional_t<Const, const Pair *, Pair *>;
        Reference operator*() const { return **position; }
        Pointer operator->() const { return position->get(); }
        basic_iterator &operator++() {
            ++position;
            return *this;
        }
        bool operator==(const basic_iterator &) const = default;
    };
    using iterator = basic_iterator<false>;
    using const_iterator = basic_iterator<true>;
    iterator begin() { return {values_.begin()}; }
    iterator end() { return {values_.end()}; }
    const_iterator begin() const { return {values_.begin()}; }
    const_iterator end() const { return {values_.end()}; }
    bool empty() const { return values_.empty(); }
    std::size_t size() const { return values_.size(); }
    const_iterator find(const Key &key) const {
        auto position =
            std::lower_bound(values_.begin(), values_.end(), key,
                             [](const auto &value, const Key &k) { return value->first < k; });
        return position != values_.end() && (*position)->first == key ? const_iterator{position}
                                                                      : end();
    }
    bool contains(const Key &key) const {
        const Pair probe{key, Value{}};
        return index_.contains(Entry{&probe});
    }
    const Value &at(const Key &key) const {
        const Pair probe{key, Value{}};
        const auto *entry = index_.find(Entry{&probe});
        if (!entry)
            gc_io::fail("missing linear-probe table key");
        return entry->pair->second;
    }
    Value &at(const Key &key) { return const_cast<Value &>(std::as_const(*this).at(key)); }
    template <class... Args> std::pair<iterator, bool> try_emplace(const Key &key, Args &&...args) {
        auto position =
            std::lower_bound(values_.begin(), values_.end(), key,
                             [](const auto &value, const Key &k) { return value->first < k; });
        if (position != values_.end() && (*position)->first == key)
            return {{position}, false};
        auto value = std::make_unique<Pair>(std::piecewise_construct, std::forward_as_tuple(key),
                                            std::forward_as_tuple(std::forward<Args>(args)...));
        index_.insert(Entry{value.get()});
        position = values_.insert(position, std::move(value));
        return {{position}, true};
    }
    template <class... Args> auto emplace(const Key &key, Args &&...args) {
        return try_emplace(key, std::forward<Args>(args)...);
    }
    Value &operator[](const Key &key) { return try_emplace(key).first->second; }
    struct node {
        std::unique_ptr<Pair> value;
        const Key &key() const { return value->first; }
        Value &mapped() { return value->second; }
    };
    node extract(iterator position) {
        auto offset = position.position - values_.cbegin();
        node result{std::move(values_[offset])};
        values_.erase(values_.begin() + offset);
        index_ = {};
        index_.reserve(values_.size());
        for (const auto &value : values_)
            index_.insert(Entry{value.get()});
        return result;
    }
};
