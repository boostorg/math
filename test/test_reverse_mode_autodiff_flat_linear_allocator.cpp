//           Copyright Maksym Zhelyeznyakov 2025-2026.
// Distributed under the Boost Software License, Version 1.0.
//      (See accompanying file LICENSE_1_0.txt or copy at
//           https://www.boost.org/LICENSE_1_0.txt)
#include "test_autodiff_reverse.hpp"
#include <cstdint>
#include <stdexcept>
#include <vector>

template <class T>
void flat_linear_allocator_constructors()
{
  size_t buffer_size = 16;
  RandomSample<T> rng{ -1, 1 };
  rdiff_detail::flat_linear_allocator<T, 16> float_allocator{};
  for (size_t i = 0; i < 2 * buffer_size - buffer_size / 2; i++) {
    float_allocator.emplace_back(rng.next());
  }

  CHECK_EQUAL(float_allocator.size(),
                    static_cast<size_t>(2 * buffer_size - buffer_size / 2));
  CHECK_EQUAL(float_allocator.capacity(),
                    static_cast<size_t>(2 * buffer_size));

  float_allocator.clear();
  CHECK_EQUAL(float_allocator.size(), static_cast<size_t>(0));
  CHECK_EQUAL(float_allocator.capacity(), buffer_size);

  for (size_t i = 0; i < 2 * buffer_size - buffer_size / 2; i++) {
    float_allocator.emplace_back(rng.next());
  }
  float_allocator.reset();
  CHECK_EQUAL(float_allocator.size(), static_cast<size_t>(0));
  CHECK_EQUAL(float_allocator.capacity(), 2 * buffer_size);

  for (size_t i = 0; i < 2 * buffer_size - buffer_size / 2; i++) {
    float_allocator.emplace_back(rng.next());
  }
  T fill_value = T(0.25);
  float_allocator.fill(fill_value);
  for (size_t i = 0; i < float_allocator.size(); i++) {
    CHECK_EQUAL(float_allocator[i], fill_value);
  }
}

template <class T>
void flat_linear_allocator_test_emplace()
{
  size_t buffer_size = 16;
  RandomSample<T> rng{ -1, 1 };
  rdiff_detail::flat_linear_allocator<T, 16> float_allocator{};
  std::vector<T> test_vector;

  for (size_t i = 0; i < 2 * buffer_size - 1; i++) {
    test_vector.push_back(rng.next());
    float_allocator.emplace_back(test_vector[i]);
  }

  auto it1 = float_allocator.template emplace_back_n<4>();
  for (size_t i = 0; i < 4; i++) {
    T literal = rng.next();
    test_vector.push_back(literal);
    *(it1 + i) = literal;
  }

  auto it2 = float_allocator.emplace_back_n(buffer_size);
  for (size_t i = 0; i < buffer_size; i++) {
    T literal = rng.next();
    test_vector.push_back(literal);
    *(it2 + i) = literal;
  }

  auto vit = test_vector.begin();
  auto alloc_it = float_allocator.begin();
  for (; vit != test_vector.end(); vit++, alloc_it++) {
    CHECK_EQUAL(*vit,
                      *alloc_it); // should be ok to check floats like this
                                  // since they are expected to be the same.
  }

  for (size_t i = 0; i < test_vector.size(); i++) {
    CHECK_EQUAL(test_vector[i],
                      float_allocator[i]); // check random access aswell;
  }

  CHECK_EQUAL(test_vector.size(), float_allocator.size());
}

template <class T>
void flat_linear_allocator_test_checkpointing()
{
  constexpr size_t buffer_size = 16;
  RandomSample<T> rng{ -1, 1 };
  rdiff_detail::flat_linear_allocator<T, buffer_size> float_allocator{};
  std::vector<size_t> checkpoint_indices{ 2, 11, 15, 16, 17, 28 };
  std::vector<T> expected_value_at_checkpoint;

  size_t ckp_id = 0;
  for (size_t i = 0; i < 2 * buffer_size; ++i) {
    T literal = rng.next();
    float_allocator.emplace_back(literal);

    if (ckp_id < checkpoint_indices.size() &&
        (i + 1) == checkpoint_indices[ckp_id]) {
      float_allocator.add_checkpoint();
      expected_value_at_checkpoint.push_back(literal);
      ++ckp_id;
    }
  }

  for (size_t i = 0; i < checkpoint_indices.size(); ++i) {
    auto it = float_allocator.checkpoint_at(i);
    if (!CHECK_TRUE(it != float_allocator.begin())) { return; }
    --it;
    CHECK_EQUAL(*it, expected_value_at_checkpoint[i]);
  }

  auto first_ckp = float_allocator.first_checkpoint();
  if (!CHECK_TRUE(first_ckp != float_allocator.begin())) { return; }
  --first_ckp;
  CHECK_EQUAL(*first_ckp, expected_value_at_checkpoint.front());

  auto last_ckp = float_allocator.last_checkpoint();
  if (!CHECK_TRUE(last_ckp != float_allocator.begin())) { return; }
  --last_ckp;
  CHECK_EQUAL(*last_ckp, expected_value_at_checkpoint.back());

  float_allocator.rewind_to_last_checkpoint();
  CHECK_EQUAL(float_allocator.size(), checkpoint_indices.back());
  CHECK_EQUAL(float_allocator.capacity(), 2 * buffer_size);
}

template <class T>
void flat_linear_allocator_test_block_reuse()
{
  constexpr size_t buffer_size = 16;
  rdiff_detail::flat_linear_allocator<T, buffer_size> a{};
  // A rewound allocator refills its blocks instead of allocating new ones.
  for (int cycle = 0; cycle < 4; ++cycle) {
    if (cycle % 2 == 0) {
      for (size_t i = 0; i < 2 * buffer_size + 1; ++i) {
        a.emplace_back(T(i));
      }
    } else {
      auto it = a.emplace_back_n(2 * buffer_size + 1);
      for (size_t i = 0; i < 2 * buffer_size + 1; ++i) {
        *(it + i) = T(i);
      }
    }
    CHECK_EQUAL(a.capacity(), 3 * buffer_size);
    for (size_t i = 0; i < a.size(); ++i) {
      CHECK_EQUAL(a[i], T(i));
    }
    a.rewind();
  }
  // emplace_back_n ending on a block boundary allocates no extra block, and can span several blocks.
  a.clear();
  a.emplace_back_n(buffer_size);
  CHECK_EQUAL(a.capacity(), buffer_size);
  a.emplace_back(T(-1));
  auto it = a.emplace_back_n(2 * buffer_size + 3);
  for (size_t i = 0; i < 2 * buffer_size + 3; ++i) {
    *(it + i) = T(i);
  }
  for (size_t i = 0; i < 2 * buffer_size + 3; ++i) {
    CHECK_EQUAL(a[buffer_size + 1 + i], T(i));
  }
  CHECK_EQUAL(a.capacity(), 4 * buffer_size);
}

struct counted
{
  static int live;
  counted() { ++live; }
  counted(const counted&) = delete;
  ~counted() { --live; }
};
int counted::live = 0;

// Rewinding destroys the discarded elements, and destruction the rest.
void flat_linear_allocator_test_destruction()
{
  {
    rdiff_detail::flat_linear_allocator<counted, 16> a{};
    a.emplace_back_n(20);
    a.add_checkpoint();
    a.emplace_back_n(5);
    a.rewind_to_last_checkpoint();
    CHECK_EQUAL(counted::live, 20);
    a.emplace_back_n(7);
    a.rewind();
    CHECK_EQUAL(counted::live, 0);
    a.emplace_back_n(3);
  }
  CHECK_EQUAL(counted::live, 0);
  {
    rdiff_detail::flat_linear_allocator<counted, 16> a{};
    a.emplace_back_n(2);
    a.add_checkpoint();
    a.emplace_back_n(3);
    a.add_checkpoint();
    a.rewind_to_checkpoint_at(0);
    a.rewind_to_last_checkpoint();
    CHECK_EQUAL(a.size(), size_t(2));
    CHECK_EQUAL(counted::live, 2);
  }
  CHECK_EQUAL(counted::live, 0);
}

// A contiguous run never straddles a block, and the backward walk visits every element latest first.
void flat_linear_allocator_test_contiguous()
{
  rdiff_detail::flat_linear_allocator<int, 16> a{};
  CHECK_EQUAL(a.emplace_back_contiguous(0), static_cast<int*>(nullptr));
  a.emplace_back_n(14);
  int* run = a.emplace_back_contiguous(3); // 14 + 3 > 16: pads 2, lands at the start of block 1
  CHECK_EQUAL(a.size(), static_cast<size_t>(19));
  CHECK_EQUAL(run, &a[16]);
  for (size_t i = 0; i < a.size(); ++i) {
    a[i] = static_cast<int>(i);
  }
  std::vector<int> seen;
  CHECK_EQUAL(a.for_each_backward_from(&a[17], [&](int& v) { seen.push_back(v); }), true);
  CHECK_EQUAL(seen.size(), static_cast<size_t>(18));
  for (size_t i = 0; i < seen.size(); ++i) {
    CHECK_EQUAL(seen[i], static_cast<int>(17 - i));
  }
  int other = 0;
  CHECK_EQUAL(a.for_each_backward_from(&other, [&](int&) { seen.clear(); }), false);
  CHECK_EQUAL(seen.size(), static_cast<size_t>(18));
  bool threw = false;
  try {
    a.emplace_back_contiguous(17);
  } catch (const std::length_error&) {
    threw = true;
  }
  CHECK_EQUAL(threw, true);
  // clear() keeps the first block: a pointer into it stays in live storage
  int* const first = &a[0];
  a.clear();
  CHECK_EQUAL(a.capacity(), static_cast<size_t>(16));
  CHECK_EQUAL(&*a.emplace_back(), first);
}

// A tape with 16-element blocks: nodes of 3 arguments pad the derivative and argument blocks, and
// backward() walks several blocks of nodes. Each node is the mean (1/2, 1/4, 1/4) of its predecessor
// taken three times, so every adjoint is 1.
void small_block_tape_test()
{
  rdiff::gradient_tape<double, 1, 16> tape;
  auto* x = tape.emplace_leaf_node();
  tape.add_checkpoint();
  for (int pass = 0; pass < 2; ++pass) {
    auto* y = x;
    for (int k = 0; k < 40; ++k) {
      auto* node = tape.emplace_active_multi_node(3);
      for (size_t i = 0; i < 3; ++i) {
        node->update_derivative_v(i, i == 0 ? 0.5 : 0.25);
        node->update_argument_ptr_at(i, y);
      }
      y = node;
    }
    tape.zero_grad();
    y->update_adjoint_v(1.0);
    tape.backward_from(y);
    CHECK_EQUAL(x->get_adjoint_v(), 1.0);
    tape.rewind_to_last_checkpoint();
  }
}

template <class T>
void second_order_tape_adds_no_first_order_nodes()
{
  auto& tape1 = rdiff::get_active_tape<T, 1>();
  auto before = tape1.end() - tape1.begin();
  (void)rdiff::get_active_tape<T, 2>();
  CHECK_EQUAL(tape1.end() - tape1.begin(), before);
}

// Elements are numbered so that a number is never used twice, by batches of numbers: an allocator that
// uses up its batch goes on in a new one, and the elements it already has keep their numbers.
void flat_linear_allocator_test_numbering()
{
  // batches of 64 numbers, blocks of 16 elements
  rdiff_detail::flat_linear_allocator<int, 16, 6> a{};
  rdiff_detail::flat_linear_allocator<int, 16, 6> b{};

  std::vector<std::uint64_t> kept;
  for (int i = 0; i < 200; ++i) {
    a.emplace_back(i);
    kept.push_back(a.last_number());
  }
  b.emplace_back(0);
  CHECK_EQUAL(a.contains(b.last_number()), false);
  // 200 elements are more than three batches, each taken from a range of 2^32 numbers
  CHECK_EQUAL(kept.back() - kept.front() >= (std::uint64_t(3) << 32), true);
  for (size_t i = 0; i < kept.size(); ++i) {
    CHECK_EQUAL(a.contains(kept[i]), true);
    CHECK_EQUAL(b.contains(kept[i]), false);
    CHECK_EQUAL(i == 0 || kept[i] > kept[i - 1], true);
  }
  CHECK_EQUAL(a.contains(a.last_number() + 1), false);

  // A rewind removes the elements past the checkpoint, and those added next get numbers not used before.
  a.add_checkpoint();
  std::uint64_t last = kept.back();
  for (int rewinds = 0; rewinds < 100; ++rewinds) {
    std::vector<std::uint64_t> added;
    for (int i = 0; i < 21; ++i) {
      a.emplace_back(i);
      added.push_back(a.last_number());
    }
    for (std::uint64_t n : added) {
      CHECK_EQUAL(a.contains(n), true);
      CHECK_EQUAL(n > last, true);
      last = n;
    }
    a.rewind_to_last_checkpoint();
    for (std::uint64_t n : added) {
      CHECK_EQUAL(a.contains(n), false);
    }
  }
  CHECK_EQUAL(a.size(), kept.size());
  for (std::uint64_t n : kept) {
    CHECK_EQUAL(a.contains(n), true);
  }

  a.clear();
  for (std::uint64_t n : kept) {
    CHECK_EQUAL(a.contains(n), false);
  }
  // Elements in one block are numbered in a row, whatever padding came before them.
  for (int i = 0; i < 40; ++i) {
    a.emplace_back_contiguous(7);
    for (std::uint64_t k = 1; k <= 7; ++k) {
      CHECK_EQUAL(a.contains(a.last_number() + 1 - k), true);
    }
    CHECK_EQUAL(a.contains(a.last_number() + 1), false);
  }
}

int main()
{
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { flat_linear_allocator_constructors<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { flat_linear_allocator_test_emplace<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { flat_linear_allocator_test_checkpointing<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, boost::mp11::mp_list<float, double, cpp_bin_float_50>>>([](auto t) { flat_linear_allocator_test_block_reuse<typename decltype(t)::type>(); });
   flat_linear_allocator_test_destruction();
   flat_linear_allocator_test_contiguous();
   small_block_tape_test();
   flat_linear_allocator_test_numbering();
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, boost::mp11::mp_list<float, double, cpp_bin_float_50>>>([](auto t) { second_order_tape_adds_no_first_order_nodes<typename decltype(t)::type>(); });
   return boost::math::test::report_errors();
}
