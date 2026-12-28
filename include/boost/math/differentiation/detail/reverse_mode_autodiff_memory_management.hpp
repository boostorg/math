//           Copyright Maksym Zhelyeznyakov 2025-2026.
// Distributed under the Boost Software License, Version 1.0.
//      (See accompanying file LICENSE_1_0.txt or copy at
//           https://www.boost.org/LICENSE_1_0.txt)

#ifndef REVERSE_MODE_AUTODIFF_MEMORY_MANAGEMENT_HPP
#define REVERSE_MODE_AUTODIFF_MEMORY_MANAGEMENT_HPP

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <atomic>
#endif
#include <boost/math/tools/assert.hpp>
#include <boost/math/tools/config.hpp>
#include <boost/math/tools/throw_exception.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#endif
BOOST_MATH_NAMESPACE_BEGIN
namespace differentiation {
namespace reverse_mode {
namespace detail {
template<typename allocator_type, size_t buffer_size>
class flat_linear_allocator_iterator
{
  /**
   * @brief enables iterating over linear allocator with
   * c++ iterators
   */
public:
  using raw_allocator_type = std::remove_const_t<allocator_type>;
  using value_type = typename allocator_type::value_type;
  using pointer = typename allocator_type::value_type*;
  using const_ptr_type = const value_type*;
  using reference = typename allocator_type::value_type&;
  using const_reference_type = const value_type&;
  using iterator_category = std::random_access_iterator_tag;
  using difference_type = ptrdiff_t;

private:
  const allocator_type* storage_ = nullptr;
  size_t index_ = 0;
  size_t begin_ = 0;
  size_t end_ = 0;

public:
  flat_linear_allocator_iterator() = default;

  explicit flat_linear_allocator_iterator(allocator_type* storage, size_t index)
    : storage_(storage)
    , index_(index)
    , begin_(0)
    , end_(storage->size())
  {
  }

  explicit flat_linear_allocator_iterator(allocator_type* storage,
                                          size_t index,
                                          size_t begin,
                                          size_t end)
    : storage_(storage)
    , index_(index)
    , begin_(begin)
    , end_(end)
  {
  }

  explicit flat_linear_allocator_iterator(const allocator_type* storage,
                                          size_t index)
    : storage_(storage)
    , index_(index)
    , begin_(0)
    , end_(storage->size())
  {
  }

  explicit flat_linear_allocator_iterator(const allocator_type* storage,
                                          size_t index,
                                          size_t begin,
                                          size_t end)
    : storage_(storage)
    , index_(index)
    , begin_(begin)
    , end_(end)
  {
  }
  reference operator*()
  {
    BOOST_MATH_ASSERT(index_ >= begin_ && index_ < end_);
    return (*storage_->data_[index_ / buffer_size])[index_ % buffer_size];
  }

  const_reference_type operator*() const
  {
    BOOST_MATH_ASSERT(index_ >= begin_ && index_ < end_);
    return (*storage_->data_[index_ / buffer_size])[index_ % buffer_size];
  }

  pointer operator->()
  {
    BOOST_MATH_ASSERT(index_ >= begin_ && index_ < end_);
    return &operator*();
  }

  const_ptr_type operator->() const
  {
    BOOST_MATH_ASSERT(index_ >= begin_ && index_ < end_);
    return &operator*();
  }
  flat_linear_allocator_iterator& operator++()
  {
    ++index_;
    return *this;
  }

  flat_linear_allocator_iterator operator++(int)
  {
    auto tmp = *this;
    ++(*this);
    return tmp;
  }

  flat_linear_allocator_iterator& operator--()
  {
    --index_;
    return *this;
  }

  flat_linear_allocator_iterator operator--(int)
  {
    auto tmp = *this;
    --(*this);
    return tmp;
  }

  bool operator==(const flat_linear_allocator_iterator& other) const
  {
    return index_ == other.index_ && storage_ == other.storage_;
  }

  bool operator!=(const flat_linear_allocator_iterator& other) const
  {
    return !(*this == other);
  }

  flat_linear_allocator_iterator operator+(difference_type n) const
  {
    return flat_linear_allocator_iterator(
      storage_, index_ + static_cast<size_t>(n), begin_, end_);
  }

  flat_linear_allocator_iterator& operator+=(difference_type n)
  {
    index_ += n;
    return *this;
  }

  flat_linear_allocator_iterator operator-(difference_type n) const
  {
    return flat_linear_allocator_iterator(storage_, index_ - n, begin_, end_);
  }
  flat_linear_allocator_iterator& operator-=(difference_type n)
  {
    index_ -= n;
    return *this;
  }

  difference_type operator-(const flat_linear_allocator_iterator& other) const
  {
    return static_cast<difference_type>(index_) -
           static_cast<difference_type>(other.index_);
  }

  reference operator[](difference_type n) { return *(*this + n); }

  const_reference_type operator[](difference_type n) const
  {
    return *(*this + n);
  }

  bool operator<(const flat_linear_allocator_iterator& other) const
  {
    return index_ < other.index_;
  }

  bool operator>(const flat_linear_allocator_iterator& other) const
  {
    return index_ > other.index_;
  }

  bool operator<=(const flat_linear_allocator_iterator& other) const
  {
    return index_ <= other.index_;
  }

  bool operator>=(const flat_linear_allocator_iterator& other) const
  {
    return index_ >= other.index_;
  }

  bool operator!() const noexcept { return storage_ == nullptr; }
};
/* memory management helps for tape */
// A batch of 2^32 numbers that no allocator has had, for flat_linear_allocator to number its elements.
inline std::uint64_t new_batch_of_numbers()
{
  static std::atomic<std::uint64_t> batches{0};
  return batches++ << 32;
}

// batch_bits is 32 except in the tests, which use up a smaller batch.
template<typename RealType, size_t buffer_size, unsigned batch_bits = 32>
class flat_linear_allocator
{
  /** @brief basically a vector<array<T*, size>>
   * intended to work like a vector that allocates memory in chunks
   * and doesn't invalidate references: blocks never move, and only clear() frees
   * them (all but the first), so a pointer to an element stays valid until the
   * element is rewound past
   * */
public:
  // store vector of unique pointers to arrays
  // to avoid vector reference invalidation
  // Uninitialized storage: elements are constructed by emplace_back. Default-constructing a whole block
  // would, for the rvar<T, 1> elements of a second-order tape, put buffer_size leaves on the first-order tape.
  struct buffer_type
  {
    alignas(RealType) unsigned char bytes[sizeof(RealType) * buffer_size];
    RealType& operator[](size_t i) noexcept { return *reinterpret_cast<RealType*>(bytes + sizeof(RealType) * i); }
    const RealType& operator[](size_t i) const noexcept { return *reinterpret_cast<const RealType*>(bytes + sizeof(RealType) * i); }
  };
  using buffer_ptr = std::unique_ptr<buffer_type>;

private:
  std::vector<buffer_ptr> data_;
  size_t total_size_ = 0;
  std::vector<size_t> checkpoints_; //{0};
  // Elements are numbered in order of creation, and a number is never used again, not even by another
  // allocator. Within a run {index, number} both count up together; removing elements starts a new run.
  std::vector<std::pair<size_t, std::uint64_t>> runs_;

  // The numbers come in batches from one counter for all allocators (see new_batch_of_numbers): an allocator
  // takes a batch when it is created and another whenever it runs out, so neither the elements one allocator
  // creates nor the number of allocators is limited, only their sum, to 2^64 numbers. A run stays within one
  // batch.
  static constexpr std::uint64_t batch_size = std::uint64_t(1) << batch_bits;
  static_assert(batch_bits <= 32 && buffer_size <= batch_size, "a block must fit in a batch of numbers");
  // The number after the current run's last.
  std::uint64_t next_number() const { return runs_.back().second + (total_size_ - runs_.back().first); }
  // How many numbers the current run's batch has left.
  std::uint64_t numbers_left() const { return (runs_.back().second | (batch_size - 1)) + 1 - next_number(); }
  // Starts a run at element n, to be called while the elements from n on are still counted. The run goes on
  // from the last number, or in a new batch if this one has less than a block's worth left: elements are
  // numbered without a check until the next block is entered, which is at most a block's worth of them.
  void start_run(size_t n)
  {
    const std::uint64_t number = numbers_left() < buffer_size ? new_batch_of_numbers() : next_number();
    while (!runs_.empty() && runs_.back().first >= n) {
      runs_.pop_back();
    }
    runs_.emplace_back(n, number);
  }

public:
  friend class flat_linear_allocator_iterator<
    flat_linear_allocator,
    buffer_size>;
  friend class flat_linear_allocator_iterator<
    const flat_linear_allocator,
    buffer_size>;
  using value_type = RealType;
  using iterator =
    flat_linear_allocator_iterator<flat_linear_allocator,
                                   buffer_size>;
  using const_iterator = flat_linear_allocator_iterator<
    const flat_linear_allocator,
    buffer_size>;

  size_t buffer_id() const noexcept { return total_size_ / buffer_size; }
  size_t item_id() const noexcept { return total_size_ % buffer_size; }

private:
  // The storage for element i <= size(); blocks are allocated on first use and kept, so a rewound tape reuses them.
  BOOST_MATH_FORCEINLINE RealType* slot(size_t i)
  {
    BOOST_MATH_ASSERT(i <= total_size_);
    if (i % buffer_size == 0) {
      enter_block(i);
    }
    return &(*data_[i / buffer_size])[i % buffer_size];
  }
  // Element i is the first of its block: allocates the block if it is new, and takes a new batch of numbers
  // if the current one could run out within the block. Kept out of line so slot() inlines to the check.
  BOOST_MATH_NOINLINE void enter_block(size_t i)
  {
    if (i / buffer_size == data_.size()) {
      data_.emplace_back(buffer_ptr(new buffer_type));
    }
    if (i == total_size_ && numbers_left() < buffer_size) {
      start_run(i);
    }
  }
  // The index of the element at address item, size() if it is not one of ours.
  size_t index_of(const RealType* const item) const
  {
    const std::less<const RealType*> lt;
    for (size_t b = 0; b < data_.size(); ++b) {
      const RealType* first = &(*data_[b])[0];
      if (!lt(item, first) && lt(item, first + buffer_size)) {
        const size_t i = b * buffer_size + static_cast<size_t>(item - first);
        return i < total_size_ ? i : total_size_;
      }
    }
    return total_size_;
  }
  // Destroys the elements from n on; their blocks are kept. Checkpoints past n are dropped.
  void truncate(size_t n)
  {
    BOOST_MATH_ASSERT(n <= total_size_);
    while (!checkpoints_.empty() && checkpoints_.back() > n) {
      checkpoints_.pop_back();
    }
    if (n == total_size_) {
      return;
    }
    for (size_t i = n; i < total_size_; ++i) {
      (*this)[i].~RealType();
    }
    start_run(n);
    total_size_ = n;
  }

public:
  flat_linear_allocator() : runs_(1, {0, new_batch_of_numbers()}) { slot(0); }
  flat_linear_allocator(const flat_linear_allocator&) = delete;
  flat_linear_allocator& operator=(const flat_linear_allocator&) = delete;
  flat_linear_allocator(flat_linear_allocator&&) = delete;
  flat_linear_allocator& operator=(flat_linear_allocator&&) = delete;
  ~flat_linear_allocator()
  {
    destroy_all();
    data_.clear();
  }

  void destroy_all()
  {
    for (size_t i = 0; i < total_size_; ++i) {
      size_t bid = i / buffer_size;
      size_t iid = i % buffer_size;
      (*data_[bid])[iid].~RealType();
    }
  }
  /** @brief
   * helper functions to clear tape and create block in tape
   */
  void clear()
  {
    destroy_all();
    data_.resize(1); // the first block is kept: a stale pointer into it is not into freed memory
    start_run(0);
    total_size_ = 0;
    checkpoints_.clear();
  }

  // doesn't delete anything, only sets the current index to zero
  void reset() { truncate(0); }
  void rewind() { truncate(0); };

  // adds current index as a checkpoint to be able to walk back to
  void add_checkpoint()
  {
    checkpoints_.push_back(total_size_);
    /*
     * if (total_size_ > 0) {
      checkpoints_.push_back(total_size_ - 1);
    } else {
      checkpoints_.push_back(0);
    }*/
  };

  /** @brief clears all checkpoints
   * */
  void reset_checkpoints() { checkpoints_.clear(); }

  void rewind_to_last_checkpoint() { truncate(checkpoints_.back()); }
  // Rewinds to the last checkpoint, and removes it. Nothing if there is none.
  void pop_checkpoint()
  {
    if (!checkpoints_.empty()) {
      rewind_to_last_checkpoint();
      checkpoints_.pop_back();
    }
  }
  void rewind_to_checkpoint_at(size_t index)
  {
    truncate(checkpoints_[index]);
  }

  void fill(const RealType& val)
  {
    for (size_t bid = 0; bid * buffer_size < total_size_; ++bid) {
      RealType* const first = &(*data_[bid])[0];
      std::fill(first, first + (std::min)(buffer_size, total_size_ - bid * buffer_size), val);
    }
  }

  /** @brief emplaces back object at end of data structure,
   * passes arguments to constructor */
  template<typename... Args>
  iterator emplace_back(Args&&... args)
  {
    new (slot(total_size_)) RealType(std::forward<Args>(args)...);
    ++total_size_;
    return iterator(this, total_size_ - 1);
  }
  /** @brief default constructs n objects at end of
   * data structure, n known at compile time */
  template<size_t n>
  iterator emplace_back_n()
  {
    return emplace_back_n(n);
  }
  /** @brief default constructs n objects at end of
   * data structure, n known at run time
   */
  iterator emplace_back_n(size_t n)
  {
    size_t first = total_size_;
    for (size_t i = 0; i < n; ++i) {
      emplace_back();
    }
    return iterator(this, first, first, total_size_);
  }
  /** @brief constructs n copies of value in one block, so they can be addressed
   * through a plain pointer: if the current block cannot take them all, its tail
   * is padded first. Returns nullptr when n == 0 */
  RealType* emplace_back_contiguous(size_t n, const RealType& value = RealType())
  {
    if (n > buffer_size) {
      BOOST_MATH_THROW_EXCEPTION(std::length_error("flat_linear_allocator: run longer than a block"));
      return nullptr;
    }
    while (n > 0 && total_size_ % buffer_size + n > buffer_size) {
      emplace_back(value);
    }
    RealType* const first = n > 0 ? slot(total_size_) : nullptr;
    for (size_t i = 0; i < n; ++i) {
      new (first + i) RealType(value);
      ++total_size_; // one at a time, so a throwing constructor leaves the size right
    }
    return first;
  }

  /** @brief the number of the last element, which must exist. (The next element's number is not known
   * before it is created, as it may be the first of a new batch.) */
  std::uint64_t last_number() const { return next_number() - 1; }
  /** @brief whether the element with this number is still here */
  bool contains(std::uint64_t number) const { return find_number(number) != nullptr; }
  /** @brief the element with this number, nullptr if it is no longer here */
  RealType* find_number(std::uint64_t number)
  {
    return const_cast<RealType*>(static_cast<const flat_linear_allocator&>(*this).find_number(number));
  }
  const RealType* find_number(std::uint64_t number) const
  {
    size_t end = total_size_;
    for (auto run = runs_.rbegin(); run != runs_.rend(); ++run) {
      if (number >= run->second) {
        if (number - run->second >= end - run->first) {
          return nullptr;
        }
        const size_t i = run->first + static_cast<size_t>(number - run->second);
        return &(*data_[i / buffer_size])[i % buffer_size];
      }
      end = run->first;
    }
    return nullptr;
  }

  /** @brief number of elements */
  size_t size() const { return total_size_; }

  /** @brief total capacity */
  size_t capacity() const { return data_.size() * buffer_size; }

  /** @brief iterator helpers */
  iterator begin() { return iterator(this, 0); }
  iterator end() { return iterator(this, total_size_); }
  const_iterator begin() const { return const_iterator(this, 0); }
  const_iterator end() const { return const_iterator(this, total_size_); }

  iterator last_checkpoint()
  {
    return iterator(this, checkpoints_.back(), 0, total_size_);
  }
  iterator first_checkpoint()
  {
    return iterator(this, checkpoints_[0], 0, total_size_);
  };
  iterator checkpoint_at(size_t index)
  {
    return iterator(this, checkpoints_[index], 0, total_size_);
  };

  /** @brief searches for item in allocator
   *  only used to find gradient nodes for propagation */
  iterator find(const RealType* const item)
  {
    return std::find_if(
      begin(), end(), [&](const RealType& val) { return &val == item; });
  }
  /** @brief calls f on the element at address item, then on every element before it;
   *  nothing if item is not one of ours. Each block is walked through a plain pointer.
   *  @return false if item is not one of ours */
  template<class F>
  bool for_each_backward_from(const RealType* const item, F f)
  {
    const size_t i = index_of(item);
    if (i == total_size_) {
      return false;
    }
    const size_t last_bid = i / buffer_size;
    for (size_t k = 0; k <= last_bid; ++k) {
      const size_t bid = last_bid - k;
      const size_t count = bid == last_bid ? i % buffer_size + 1 : buffer_size;
      RealType* const first = &(*data_[bid])[0];
      std::for_each(std::make_reverse_iterator(first + count), std::make_reverse_iterator(first), f);
    }
    return true;
  }
  /** @brief vector like access,
   *  currently unused anywhere but very useful for debugging
   */
  RealType& operator[](std::size_t i)
  {
    BOOST_MATH_ASSERT(i < total_size_);
    return (*data_[i / buffer_size])[i % buffer_size];
  }
  const RealType& operator[](std::size_t i) const
  {
    BOOST_MATH_ASSERT(i < total_size_);
    return (*data_[i / buffer_size])[i % buffer_size];
  }
};
} // namespace detail
} // namespace reverse_mode
} // namespace differentiation
BOOST_MATH_NAMESPACE_END

#endif
