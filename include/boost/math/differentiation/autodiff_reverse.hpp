//           Copyright Maksym Zhelyeznyakov 2025-2026.
// Distributed under the Boost Software License, Version 1.0.
//      (See accompanying file LICENSE_1_0.txt or copy at
//           https://www.boost.org/LICENSE_1_0.txt)
#ifndef BOOST_MATH_DIFFERENTIATION_AUTODIFF_REVERSE_HPP
#define BOOST_MATH_DIFFERENTIATION_AUTODIFF_REVERSE_HPP

#include <boost/math/constants/constants.hpp>

#if defined(BOOST_MATH_REVERSE_MODE_ET_OFF) && defined(BOOST_MATH_REVERSE_MODE_ET_ON)
#error "Cannot define both BOOST_MATH_REVERSE_MODE_ET_OFF and BOOST_MATH_REVERSE_MODE_ET_ON"
#endif

#if !defined(BOOST_MATH_REVERSE_MODE_ET_OFF) && !defined(BOOST_MATH_REVERSE_MODE_ET_ON)
#define BOOST_MATH_REVERSE_MODE_ET_ON
#endif

#ifdef BOOST_MATH_REVERSE_MODE_ET_ON
#include <boost/math/differentiation/detail/reverse_mode_autodiff_basic_ops_et.hpp>
#include <boost/math/differentiation/detail/reverse_mode_autodiff_stl_et.hpp>
#else
#include <boost/math/differentiation/detail/reverse_mode_autodiff_basic_ops_no_et.hpp>
#include <boost/math/differentiation/detail/reverse_mode_autodiff_stl_no_et.hpp>
#endif

#include <boost/math/differentiation/detail/reverse_mode_autodiff_comparison_operator_overloads.hpp>
#include <boost/math/differentiation/detail/reverse_mode_autodiff_erf_overloads.hpp>
#include <boost/math/differentiation/detail/reverse_mode_autodiff_expression_template_base.hpp>
#include <boost/math/differentiation/detail/reverse_mode_autodiff_memory_management.hpp>
#include <boost/math/special_functions/acosh.hpp>
#include <boost/math/special_functions/asinh.hpp>
#include <boost/math/special_functions/atanh.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/erf.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/lambert_w.hpp>
#include <boost/math/special_functions/polygamma.hpp>
#include <boost/math/special_functions/round.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/tools/config.hpp>
#include <boost/math/tools/promotion.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <type_traits>
#include <vector>
#endif
#define BOOST_MATH_BUFFER_SIZE 65536

BOOST_MATH_NAMESPACE_BEGIN
namespace differentiation {
namespace reverse_mode {

/* forward declarations for utitlity functions */
template<typename RealType, size_t DerivativeOrder, class DerivedExpression>
struct expression;

template<typename RealType, size_t DerivativeOrder>
class rvar;

template<typename RealType,
         size_t DerivativeOrder,
         typename LHS,
         typename RHS,
         typename ConcreteBinaryOperation>
struct abstract_binary_expression;

template<typename RealType, size_t DerivativeOrder, typename ARG, typename ConcreteBinaryOperation>
struct abstract_unary_expression;

template<typename RealType, size_t DerivativeOrder>
class gradient_node; // forward declaration for tape

namespace detail {
// Constants and placeholders that make no node on the lower order tapes.
template<typename T>
struct unrecorded
{
    static T make(const T &value = T()) { return value; }
    static T chain_product(const T &a, const T &b) { return a * b; }
};
template<typename RealType, size_t DerivativeOrder>
struct unrecorded<rvar<RealType, DerivativeOrder>>
{
    using var = rvar<RealType, DerivativeOrder>;
    static var make(const RealType &value = RealType()) { return var(unrecorded{}, value); }
    // a * b, which is unrecorded too if both are, and the other factor if one is the constant 1
    static var chain_product(const var &a, const var &b)
    {
        if (a.is_unrecorded() && a.item() == 1)
            return b;
        if (b.is_unrecorded() && b.item() == 1)
            return a;
        return a.is_unrecorded() && b.is_unrecorded() ? make(a.item() * b.item()) : var(a * b);
    }
};
} // namespace detail
// manages nodes in computational graph
template<typename RealType, size_t DerivativeOrder, size_t buffer_size = BOOST_MATH_BUFFER_SIZE>
class gradient_tape
{
    /** @brief tape (graph) management class for autodiff
   *  holds all the data structures for autodiff */
private:
    /* type decays to order - 1 to support higher order derivatives */
    using inner_t = rvar_t<RealType, DerivativeOrder - 1>;
    /* adjoints are the overall derivative, and derivatives are the "local"
   * derivative */
    detail::flat_linear_allocator<inner_t, buffer_size>                   adjoints_;
    detail::flat_linear_allocator<inner_t, buffer_size>                   derivatives_;
    detail::flat_linear_allocator<gradient_node<RealType, DerivativeOrder>, buffer_size>
        gradient_nodes_;
    detail::flat_linear_allocator<gradient_node<RealType, DerivativeOrder> *, buffer_size>
        argument_nodes_;

    // compile time check if emplace_back calls on zero
    template<size_t n>
    gradient_node<RealType, DerivativeOrder> *fill_node_at_compile_time(
        std::true_type, gradient_node<RealType, DerivativeOrder> *node_ptr)
    {
        node_ptr->derivatives_    = derivatives_.emplace_back_contiguous(n, detail::unrecorded<inner_t>::make());
        node_ptr->argument_nodes_ = argument_nodes_.emplace_back_contiguous(n);
        return node_ptr;
    }

    template<size_t n>
    gradient_node<RealType, DerivativeOrder> *fill_node_at_compile_time(
        std::false_type, gradient_node<RealType, DerivativeOrder> *node_ptr)
    {
        node_ptr->derivatives_       = nullptr;
        node_ptr->argument_adjoints_ = nullptr;
        node_ptr->argument_nodes_    = nullptr;
        return node_ptr;
    }

    friend class rvar<RealType, DerivativeOrder>;
    // the node with this number, nullptr if it is no longer on the tape
    gradient_node<RealType, DerivativeOrder> *find_number(std::uint64_t number)
    {
        return gradient_nodes_.find_number(number);
    }

public:
    /* gradient node stores plain pointers to its adjoint, derivatives and arguments:
   * the allocators never move an element (see flat_linear_allocator), and
   * emplace_back_contiguous keeps a node's derivatives/arguments in one block */
    using adjoint_iterator     = inner_t *;
    using derivatives_iterator = inner_t *;
    using gradient_nodes_iterator =
        typename detail::flat_linear_allocator<gradient_node<RealType, DerivativeOrder>,
                                               buffer_size>::iterator;
    using argument_nodes_iterator = gradient_node<RealType, DerivativeOrder> **;

    gradient_tape() { clear(); };

    gradient_tape(const gradient_tape &)            = delete;
    gradient_tape &operator=(const gradient_tape &) = delete;
    gradient_tape(gradient_tape &&other)            = delete;
    gradient_tape operator=(gradient_tape &&other)  = delete;
    ~gradient_tape() noexcept { clear(); }
    void clear()
    {
        adjoints_.clear();
        derivatives_.clear();
        gradient_nodes_.clear();
        argument_nodes_.clear();
    }

    // no derivatives or arguments
    gradient_node<RealType, DerivativeOrder> *emplace_leaf_node()
    {
        gradient_node<RealType, DerivativeOrder> *node = &*gradient_nodes_.emplace_back();
        node->adjoint_                = &*adjoints_.emplace_back();
        node->derivatives_            = derivatives_iterator();    // nullptr;
        node->argument_nodes_         = argument_nodes_iterator(); // nullptr;

        return node;
    };

    // single argument, single derivative
    gradient_node<RealType, DerivativeOrder> *emplace_active_unary_node()
    {
        gradient_node<RealType, DerivativeOrder> *node = &*gradient_nodes_.emplace_back();
        node->n_                      = 1;
        node->adjoint_                = &*adjoints_.emplace_back();
        node->derivatives_            = &*derivatives_.emplace_back();

        return node;
    };

    // arbitrary number of arguments/derivatives (compile time)
    template<size_t n>
    gradient_node<RealType, DerivativeOrder> *emplace_active_multi_node()
    {
        static_assert(n <= buffer_size, "A node cannot have more arguments than buffer_size.");
        gradient_node<RealType, DerivativeOrder> *node = &*gradient_nodes_.emplace_back();
        node->n_                      = n;
        node->adjoint_                = &*adjoints_.emplace_back();
        // emulate if constexpr
        return fill_node_at_compile_time<n>(std::integral_constant<bool, (n > 0)>{}, node);
    }

    // same as above at runtime
    gradient_node<RealType, DerivativeOrder> *emplace_active_multi_node(size_t n)
    {
        gradient_node<RealType, DerivativeOrder> *node = &*gradient_nodes_.emplace_back();
        node->n_                      = n;
        node->adjoint_                = &*adjoints_.emplace_back();
        if (n > 0) {
            node->derivatives_    = derivatives_.emplace_back_contiguous(n, detail::unrecorded<inner_t>::make());
            node->argument_nodes_ = argument_nodes_.emplace_back_contiguous(n);
        }
        return node;
    };
    // nodes are numbered, so that a variable can tell whether its node is still on the tape
    std::uint64_t last_number() const { return gradient_nodes_.last_number(); }
    bool          contains(std::uint64_t number) const { return gradient_nodes_.contains(number); }

    /* manual reset button for all adjoints */
    void zero_grad()
    {
        const RealType zero = RealType(0.0);
        adjoints_.fill(zero);
    }

    // return type is an iterator
    auto begin() { return gradient_nodes_.begin(); }
    auto end() { return gradient_nodes_.end(); }
    auto find(gradient_node<RealType, DerivativeOrder> *node)
    {
        return gradient_nodes_.find(node);
    };
    // calls backward() on node, then on every node recorded before it
    void backward_from(gradient_node<RealType, DerivativeOrder> *node)
    {
        const bool found = gradient_nodes_.for_each_backward_from(
            node, [](gradient_node<RealType, DerivativeOrder> &n) { n.backward(); });
        BOOST_MATH_ASSERT(found);
        static_cast<void>(found);
    }
    void add_checkpoint()
    {
        gradient_nodes_.add_checkpoint();
        adjoints_.add_checkpoint();
        derivatives_.add_checkpoint();
        argument_nodes_.add_checkpoint();
    };

    auto last_checkpoint() { return gradient_nodes_.last_checkpoint(); };
    auto first_checkpoint() { return gradient_nodes_.last_checkpoint(); };
    auto checkpoint_at(size_t index) { return gradient_nodes_.get_checkpoint_at(index); };
    void rewind_to_last_checkpoint()
    {
        gradient_nodes_.rewind_to_last_checkpoint();
        adjoints_.rewind_to_last_checkpoint();
        derivatives_.rewind_to_last_checkpoint();
        argument_nodes_.rewind_to_last_checkpoint();
    };
    // Rewinds to the last checkpoint, and removes it: the tape is as it was when that checkpoint was added.
    void pop_checkpoint()
    {
        gradient_nodes_.pop_checkpoint();
        adjoints_.pop_checkpoint();
        derivatives_.pop_checkpoint();
        argument_nodes_.pop_checkpoint();
    }
    void rewind_to_checkpoint_at(size_t index) // index is "checkpoint" index. so
                                               // order which checkpoint was set
    {
        gradient_nodes_.rewind_to_checkpoint_at(index);
        adjoints_.rewind_to_checkpoint_at(index);
        derivatives_.rewind_to_checkpoint_at(index);
        argument_nodes_.rewind_to_checkpoint_at(index);
    }

    // rewind to beginning of computational graph
    void rewind()
    {
        gradient_nodes_.rewind();
        adjoints_.rewind();
        derivatives_.rewind();
        argument_nodes_.rewind();
    }

    // random acces
    gradient_node<RealType, DerivativeOrder> &operator[](size_t i) { return gradient_nodes_[i]; }
    const gradient_node<RealType, DerivativeOrder> &operator[](size_t i) const
    {
        return gradient_nodes_[i];
    }
};
// class rvar;
template<typename RealType, size_t DerivativeOrder> // no CRTP, just storage
class gradient_node
{
    /*
   * @brief manages adjoints, derivatives, and stores points to argument
   * adjoints pointers to arguments aren't needed here
   * */
public:
    using adjoint_iterator = typename gradient_tape<RealType, DerivativeOrder>::adjoint_iterator;
    using derivatives_iterator =
        typename gradient_tape<RealType, DerivativeOrder>::derivatives_iterator;
    using argument_nodes_iterator =
        typename gradient_tape<RealType, DerivativeOrder>::argument_nodes_iterator;

private:
    size_t n_;
    using inner_t = rvar_t<RealType, DerivativeOrder - 1>;
    adjoint_iterator        adjoint_;
    derivatives_iterator    derivatives_;
    argument_nodes_iterator argument_nodes_;

public:
    template<typename, size_t, size_t>
    friend class gradient_tape; // of any block size
    friend class rvar<RealType, DerivativeOrder>;

    gradient_node() = default;
    explicit gradient_node(const size_t n)
        : n_(n)
        , adjoint_(nullptr)
        , derivatives_(nullptr)
    {}
    explicit gradient_node(const size_t                      n,
                           RealType                         *adjoint,
                           RealType                         *derivatives,
                           rvar<RealType, DerivativeOrder> **arguments)
        : n_(n)
        , adjoint_(adjoint)
        , derivatives_(derivatives)
    { static_cast<void>(arguments); }

    inner_t get_adjoint_v() const { return *adjoint_; }
    inner_t get_derivative_v(size_t arg_id) const { return derivatives_[static_cast<ptrdiff_t>(arg_id)]; };
    inner_t get_argument_adjoint_v(size_t arg_id) const
    {
        return *argument_nodes_[static_cast<ptrdiff_t>(arg_id)]->adjoint_;
    }

    adjoint_iterator get_adjoint_ptr() { return adjoint_; }
    adjoint_iterator get_adjoint_ptr() const { return adjoint_; };
    void             update_adjoint_v(inner_t value) { *adjoint_ = value; };
    void update_derivative_v(size_t arg_id, inner_t value) { derivatives_[static_cast<ptrdiff_t>(arg_id)] = value; };
    void update_argument_adj_v(size_t arg_id, inner_t value)
    {
        argument_nodes_[static_cast<ptrdiff_t>(arg_id)]->update_adjoint_v(value);
    };
    void update_argument_ptr_at(size_t arg_id, gradient_node<RealType, DerivativeOrder> *node_ptr)
    {
        argument_nodes_[static_cast<ptrdiff_t>(arg_id)] = node_ptr;
    }

    static bool is_zero(const RealType &a) { return a == 0; }
    template<class U>
    static bool is_zero(const U &) { return false; }

    void backward()
    {
        if (!n_) // leaf node
            return;

        // A zero adjoint of higher order still carries derivatives: skip only order 1.
        if (!adjoint_ || is_zero(*adjoint_))
            return;

        if (!argument_nodes_) // no arguments
            return;

        if (!derivatives_) // no derivatives
            return;

        for (size_t i = 0; i < n_; ++i) {
            if (!argument_nodes_[i]) // a constant
                continue;
            auto adjoint          = get_adjoint_v();
            auto derivative       = get_derivative_v(i);
            auto argument_adjoint = get_argument_adjoint_v(i);
            update_argument_adj_v(i, argument_adjoint + derivative * adjoint);
        }
    }
};

/****************************************************************************************************************/
template<typename RealType, size_t DerivativeOrder>
inline gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &get_active_tape()
{
    static BOOST_MATH_THREAD_LOCAL gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE>
                                   tape;
    return tape;
}

template<typename RealType, size_t DerivativeOrder = 1>
class rvar : public expression<RealType, DerivativeOrder, rvar<RealType, DerivativeOrder>>
{
private:
    using inner_t = rvar_t<RealType, DerivativeOrder - 1>;
    friend class gradient_node<RealType, DerivativeOrder>;
    inner_t                  value_;
    std::uint64_t            number_; // of its node: finds it on the tape, or tells that it is gone
    template<typename, size_t>
    friend class rvar;
    template<typename>
    friend struct detail::unrecorded;
    static constexpr std::uint64_t unrecorded_number = ~std::uint64_t(0); // of no node
    rvar(detail::unrecorded<rvar>, const RealType &value)
        : value_(detail::unrecorded<inner_t>::make(value))
        , number_(unrecorded_number)
    {}
    bool is_unrecorded() const { return number_ == unrecorded_number; }
    /*****************************************************************************************/
    /**
     * @brief implementation helpers for get_value_at
     */
    template<size_t target_order, size_t current_order>
    struct get_value_at_impl
    {
        static_assert(target_order <= current_order, "Requested depth exceeds variable order.");

        /** @return value_ at rvar_t<T,current_order - 1>
         */
        static auto &get(rvar<RealType, current_order> &v)
        {
            return get_value_at_impl<target_order, current_order - 1>::get(v.get_value());
        }
        /** @return const value_ at rvar_t<T,current_order - 1>
         */
        static const auto &get(const rvar<RealType, current_order> &v)
        {
            return get_value_at_impl<target_order, current_order - 1>::get(v.get_value());
        }
    };

    /** @brief base case specialization for target_order == current order
     */
    template<size_t target_order>
    struct get_value_at_impl<target_order, target_order>
    {
        /** @return value_ at rvar_t<T,target_order>
         */
        static auto       &get(rvar<RealType, target_order> &v) { return v; }
        /** @return const value_ at rvar_t<T,target_order>
         */
        static const auto &get(const rvar<RealType, target_order> &v) { return v; }
    };
    /*****************************************************************************************/
    gradient_node<RealType, DerivativeOrder> *make_leaf_node()
    {
        gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &tape
            = get_active_tape<RealType, DerivativeOrder>();
        gradient_node<RealType, DerivativeOrder> *node = tape.emplace_leaf_node();
        number_                                    = tape.last_number();
        return node;
    }

    void make_unary_node()
    {
        gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &tape
            = get_active_tape<RealType, DerivativeOrder>();
        tape.emplace_active_unary_node();
        number_                                    = tape.last_number();
    }

    void make_multi_node(size_t n)
    {
        gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &tape
            = get_active_tape<RealType, DerivativeOrder>();
        tape.emplace_active_multi_node(n);
        number_                                    = tape.last_number();
    }

    template<size_t n>
    gradient_node<RealType, DerivativeOrder> *make_multi_node()
    {
        gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &tape
            = get_active_tape<RealType, DerivativeOrder>();
        gradient_node<RealType, DerivativeOrder> *node = tape.template emplace_active_multi_node<n>();
        number_                                    = tape.last_number();
        return node;
    }

    // nullptr once the tape is cleared or rewound past the node
    gradient_node<RealType, DerivativeOrder> *find_node() const
    {
        return get_active_tape<RealType, DerivativeOrder>().find_number(number_);
    }
    gradient_node<RealType, DerivativeOrder> *ensure_on_tape()
    {
        gradient_node<RealType, DerivativeOrder> *node = find_node();
        return node ? node : make_leaf_node();
    }

    template<typename E>
    rvar(const E &expr, const detail::evaluation<E> &values)
        : value_(values.value)
    {
        make_rvar_from_expr(expr, values);
    }
    template<typename E>
    void make_rvar_from_expr(const E &expr, const detail::evaluation<E> &values)
    {
        auto *node = make_multi_node<detail::count_rvars<E, DerivativeOrder>>();
        values.template propagate<0>(expr, node, detail::unrecorded<inner_t>::make(static_cast<RealType>(1.0)));
    }
    RealType get_item_impl(std::true_type) const
    {
        return value_.get_item_impl(std::integral_constant<bool, (DerivativeOrder - 1 > 1)>{});
    }

    RealType get_item_impl(std::false_type) const { return value_; }

public:
    using value_type                          = RealType;
    static constexpr size_t DerivativeOrder_v = DerivativeOrder;
    rvar()
        : value_()
    {
        make_leaf_node();
    }
    rvar(const RealType value)
        : value_(inner_t{static_cast<RealType>(value)})
    {
        make_leaf_node();
    }

    rvar &operator=(RealType v)
    {
        value_ = inner_t(v);
        ensure_on_tape();
        return *this;
    }
    rvar(const rvar<RealType, DerivativeOrder> &other)            = default;
    rvar &operator=(const rvar<RealType, DerivativeOrder> &other) = default;

    template<size_t arg_index>
    void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        // A variable that outlives its node is a constant, such as a coefficient in a function-local static.
        node->update_argument_ptr_at(arg_index, find_node());
        node->update_derivative_v(arg_index, adj);
    }

    /** @brief f(argument), given f's value and derivative there */
    rvar(const rvar &argument, const inner_t &value, const inner_t &derivative)
        : value_(value)
    {
        argument.template propagatex<0>(make_multi_node<1>(), derivative);
    }

    template<class E>
    rvar(const expression<RealType, DerivativeOrder, E> &expr)
        : rvar(static_cast<const E &>(expr), detail::evaluation<E>(static_cast<const E &>(expr)))
    {}

    template<typename T,
             typename = std::enable_if_t<is_floating_point_v<T> && !is_same_v<T, RealType>>>
    rvar(T v)
        : value_(inner_t{static_cast<RealType>(v)})
    {
        make_leaf_node();
    }

    template<class E>
    rvar &operator=(const expression<RealType, DerivativeOrder, E> &expr)
    {
        const detail::evaluation<E> values(static_cast<const E &>(expr));
        value_ = values.value;
        make_rvar_from_expr(static_cast<const E &>(expr), values);
        return *this;
    }
    /***************************************************************************************************/
    template<class E>
    rvar<RealType, DerivativeOrder> &operator+=(const expression<RealType, DerivativeOrder, E> &expr)
    {
        *this = *this + expr;
        return *this;
    }

    template<class E>
    rvar<RealType, DerivativeOrder> &operator*=(const expression<RealType, DerivativeOrder, E> &expr)
    {
        *this = *this * expr;
        return *this;
    }

    template<class E>
    rvar<RealType, DerivativeOrder> &operator-=(const expression<RealType, DerivativeOrder, E> &expr)
    {
        *this = *this - expr;
        return *this;
    }

    template<class E>
    rvar<RealType, DerivativeOrder> &operator/=(const expression<RealType, DerivativeOrder, E> &expr)
    {
        *this = *this / expr;
        return *this;
    }
    /***************************************************************************************************/
    rvar<RealType, DerivativeOrder> &operator+=(const RealType &v)
    {
        *this = *this + v;
        return *this;
    }

    rvar<RealType, DerivativeOrder> &operator*=(const RealType &v)
    {
        *this = *this * v;
        return *this;
    }

    rvar<RealType, DerivativeOrder> &operator-=(const RealType &v)
    {
        *this = *this - v;
        return *this;
    }

    rvar<RealType, DerivativeOrder> &operator/=(const RealType &v)
    {
        *this = *this / v;
        return *this;
    }

    /***************************************************************************************************/
    const inner_t &adjoint() const
    {
        if (const auto *node = find_node())
            return *node->get_adjoint_ptr();
        // A variable whose node is gone is a constant.
        static const inner_t zero{};
        return zero;
    }
    inner_t       &adjoint()
    {
        return *ensure_on_tape()->get_adjoint_ptr();
    }

    const inner_t &evaluate() const { return value_; };
    inner_t       &get_value() { return value_; };

    explicit operator RealType() const { return item(); }

    explicit       operator int() const { return static_cast<int>(item()); }
    explicit       operator long() const { return static_cast<long>(item()); }
    explicit       operator long long() const { return static_cast<long long>(item()); }

    /**
     *  @brief same as evaluate but returns proper depth for higher order derivatives
     *  @return value_ at depth N
     */
    template<size_t N>
    auto &get_value_at()
    {
        static_assert(N <= DerivativeOrder, "Requested depth exceeds variable order.");
        return get_value_at_impl<N, DerivativeOrder>::get(*this);
    }
    /** @brief same as above but const
     */
    template<size_t N>
    const auto &get_value_at() const
    {
        static_assert(N <= DerivativeOrder, "Requested depth exceeds variable order.");
        return get_value_at_impl<N, DerivativeOrder>::get(*this);
    }

    RealType item() const
    {
        return get_item_impl(std::integral_constant<bool, (DerivativeOrder > 1)>{});
    }

    void backward()
    {
        gradient_tape<RealType, DerivativeOrder, BOOST_MATH_BUFFER_SIZE> &tape
            = get_active_tape<RealType, DerivativeOrder>();
        auto *node = ensure_on_tape(); // f may be a constant
        node->update_adjoint_v(inner_t(static_cast<RealType>(1.0)));
        tape.backward_from(node);
    }

    void set_item(RealType value) { value_ = inner_t(value); }
};

template<typename RealType, size_t DerivativeOrder>
std::ostream &operator<<(std::ostream &os, const rvar<RealType, DerivativeOrder> var)
{
    os << "rvar<" << DerivativeOrder << ">(" << var.item() << "," << var.adjoint() << ")";
    return os;
}

template<typename RealType, size_t DerivativeOrder, typename E>
std::ostream &operator<<(std::ostream &os, const expression<RealType, DerivativeOrder, E> &expr)
{
    rvar<RealType, DerivativeOrder> tmp = expr;
    os << "rvar<" << DerivativeOrder << ">(" << tmp.item() << "," << tmp.adjoint() << ")";
    return os;
}

template<typename RealType, size_t DerivativeOrder>
rvar<RealType, DerivativeOrder> make_rvar(const RealType v)
{
    static_assert(DerivativeOrder > 0, "rvar order must be >= 1");
    return rvar<RealType, DerivativeOrder>(v);
}
template<typename RealType, size_t DerivativeOrder, typename E>
rvar<RealType, DerivativeOrder> make_rvar(const expression<RealType, DerivativeOrder, E> &expr)
{
    static_assert(DerivativeOrder > 0, "rvar order must be >= 1");
    return rvar<RealType, DerivativeOrder>(expr);
}

// The value is a*b + c rounded twice, not once; the derivatives are exact either way.
template<typename RealType, size_t DerivativeOrder, typename A, typename B, typename C>
rvar<RealType, DerivativeOrder> fma(const expression<RealType, DerivativeOrder, A> &a,
                                    const expression<RealType, DerivativeOrder, B> &b,
                                    const expression<RealType, DerivativeOrder, C> &c)
{
    return a * b + c;
}

namespace detail {

/** @brief helper overload for grad implementation.
 *  @return vector<rvar<T,order-1> of gradients of the autodiff graph.
 *  specialization for autodiffing through autodiff. i.e. being able to
 *  compute higher order grads
*/
template<typename RealType, size_t DerivativeOrder>
struct grad_op_impl
{
    std::vector<rvar<RealType, DerivativeOrder - 1>> operator()(
        rvar<RealType, DerivativeOrder> &f, std::vector<rvar<RealType, DerivativeOrder> *> &x)
    {
        auto &tape = get_active_tape<RealType, DerivativeOrder>();
        tape.zero_grad();
        f.backward();

        std::vector<rvar<RealType, DerivativeOrder - 1>> gradient_vector;
        gradient_vector.reserve(x.size());

        for (auto &xi : x) {
            gradient_vector.emplace_back(xi->adjoint());
        }
        return gradient_vector;
    }
};
/** @brief helper overload for grad implementation.
 *  @return vector<T> of gradients of the autodiff graph.
 *          base specialization for order 1 autodiff
*/
template<typename T>
struct grad_op_impl<T, 1>
{
    std::vector<T> operator()(rvar<T, 1> &f, std::vector<rvar<T, 1> *> &x)
    {
        gradient_tape<T, 1, BOOST_MATH_BUFFER_SIZE> &tape = get_active_tape<T, 1>();
        tape.zero_grad();
        f.backward();
        std::vector<T> gradient_vector;
        gradient_vector.reserve(x.size());
        for (auto &xi : x) {
            gradient_vector.push_back(xi->adjoint());
        }
        return gradient_vector;
    }
};

/** @brief helper overload for higher order autodiff
 *  @return nested vector representing N-d tensor of
 *      higher order derivatives
 */
template<size_t N,
         typename RealType,
         size_t DerivativeOrder_1,
         size_t DerivativeOrder_2,
         typename Enable = void>
struct grad_nd_impl
{
    auto operator()(rvar<RealType, DerivativeOrder_1>                &f,
                    std::vector<rvar<RealType, DerivativeOrder_2> *> &x)
    {
        static_assert(N > 1, "N must be greater than 1 for this template");

        auto current_grad = grad(f, x); // vector<rvar<T,DerivativeOrder_1-1>> or vector<T>

        std::vector<decltype(grad_nd_impl<N - 1, RealType, DerivativeOrder_1 - 1, DerivativeOrder_2>()(
            current_grad[0], x))>
            result;
        result.reserve(current_grad.size());

        for (auto &g_i : current_grad) {
            result.push_back(
                grad_nd_impl<N - 1, RealType, DerivativeOrder_1 - 1, DerivativeOrder_2>()(g_i, x));
        }
        return result;
    }
};
/** @brief spcialization for order = 1,
 *  @return vector<rvar<T,DerivativeOrder_1-1>> gradients */
template<typename RealType, size_t DerivativeOrder_1, size_t DerivativeOrder_2>
struct grad_nd_impl<1, RealType, DerivativeOrder_1, DerivativeOrder_2>
{
    auto operator()(rvar<RealType, DerivativeOrder_1>                &f,
                    std::vector<rvar<RealType, DerivativeOrder_2> *> &x)
    {
        return grad(f, x);
    }
};

template<typename ptr>
struct rvar_order;

template<typename RealType, size_t DerivativeOrder>
struct rvar_order<rvar<RealType, DerivativeOrder> *>
{
    static constexpr size_t value = DerivativeOrder;
};

} // namespace detail

/**
 * @brief grad computes gradient with respect to vector of pointers x
 * @param f -> computational graph
 * @param x -> variables gradients to record. Note ALL gradients of the graph
 *             are computed simultaneously, only the ones w.r.t. x are returned
 * @return vector<rvar<T,DerivativeOrder_1 - 1> of gradients. in the case of DerivativeOrder_1 = 1
 *            rvar<T,DerivativeOrder_1-1> decays to T
 *
 * safe to call recursively with grad(grad(grad...
 */
template<typename RealType, size_t DerivativeOrder_1, size_t DerivativeOrder_2>
auto grad(rvar<RealType, DerivativeOrder_1> &f, std::vector<rvar<RealType, DerivativeOrder_2> *> &x)
{
    static_assert(DerivativeOrder_1 <= DerivativeOrder_2,
                  "variable differentiating w.r.t. must have order >= function order");
    std::vector<rvar<RealType, DerivativeOrder_1> *> xx;
    xx.reserve(x.size());
    for (auto &xi : x)
        xx.push_back(&(xi->template get_value_at<DerivativeOrder_1>()));
    return detail::grad_op_impl<RealType, DerivativeOrder_1>{}(f, xx);
}
/** @brief variadic overload of above
 */
template<typename RealType, size_t DerivativeOrder_1, typename First, typename... Other>
auto grad(rvar<RealType, DerivativeOrder_1> &f, First first, Other... other)
{
    constexpr size_t DerivativeOrder_2 = detail::rvar_order<First>::value;
    static_assert(DerivativeOrder_1 <= DerivativeOrder_2,
                  "variable differentiating w.r.t. must have order >= function order");
    std::vector<rvar<RealType, DerivativeOrder_2> *> x_vec = {first, other...};
    return grad(f, x_vec);
}

/** @brief computes hessian matrix of computational graph w.r.t.
 *         vector of variables x.
 *  @return std::vector<std::vector<rvar<T,DerivativeOrder_1-2>> hessian matrix
 *          rvar<T,2> decays to T
 *
 *  NOT recursion safe, cannot do hess(hess(
 */
template<typename RealType, size_t DerivativeOrder_1, size_t DerivativeOrder_2>
auto hess(rvar<RealType, DerivativeOrder_1> &f, std::vector<rvar<RealType, DerivativeOrder_2> *> &x)
{
    return detail::grad_nd_impl<2, RealType, DerivativeOrder_1, DerivativeOrder_2>{}(f, x);
}
/** @brief variadic overload of above
 */
template<typename RealType, size_t DerivativeOrder_1, typename First, typename... Other>
auto hess(rvar<RealType, DerivativeOrder_1> &f, First first, Other... other)
{
    constexpr size_t DerivativeOrder_2                     = detail::rvar_order<First>::value;
    std::vector<rvar<RealType, DerivativeOrder_2> *> x_vec = {first, other...};
    return hess(f, x_vec);
}

/** @brief comput N'th gradient of computational graph w.r.t. x
 *  @return vector<vector<.... up N nestings representing tensor
 *          of gradients of order N
 *
 *  NOT recursively safe, cannot do grad_nd(grad_nd(... etc...
 */
template<size_t N, typename RealType, size_t DerivativeOrder_1, size_t DerivativeOrder_2>
auto grad_nd(rvar<RealType, DerivativeOrder_1>                &f,
             std::vector<rvar<RealType, DerivativeOrder_2> *> &x)
{
    static_assert(DerivativeOrder_1 >= N, "Function order must be at least N");
    static_assert(DerivativeOrder_2 >= DerivativeOrder_1,
                  "Variable order must be at least function order");

    return detail::grad_nd_impl<N, RealType, DerivativeOrder_1, DerivativeOrder_2>()(f, x);
}

/** @brief variadic overload of above
 */
template<size_t N, typename ftype, typename First, typename... Other>
auto grad_nd(ftype &f, First first, Other... other)
{
    using RealType                                         = typename ftype::value_type;
    constexpr size_t DerivativeOrder_1                     = detail::rvar_order<ftype *>::value;
    constexpr size_t DerivativeOrder_2                     = detail::rvar_order<First>::value;
    std::vector<rvar<RealType, DerivativeOrder_2> *> x_vec = {first, other...};
    return detail::grad_nd_impl<N, RealType, DerivativeOrder_1, DerivativeOrder_1>{}(f, x_vec);
}

namespace detail {
// polygamma(n, x), whose derivative is polygamma(n + 1, x)
template<typename RealType, typename Policy>
RealType polygamma_imp(int n, const RealType &x, const Policy &pol)
{
    return BOOST_MATH_NAMESPACE::polygamma(n, x, pol);
}
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> polygamma_imp(int n, const rvar<RealType, N> &x, const Policy &pol)
{
    return {x, polygamma_imp(n, x.evaluate(), pol), polygamma_imp(n + 1, x.evaluate(), pol)};
}
} // namespace detail

/* The gamma functions look these up by ADL. Differentiating the scalar algorithms instead gives zero
 * wherever they read a factorial from a table. */
template<typename RealType, size_t N, typename Policy, typename Lanczos>
rvar<RealType, N> gamma_imp(rvar<RealType, N> x, const Policy &pol, const Lanczos &)
{
    const rvar_t<RealType, N - 1> value = BOOST_MATH_NAMESPACE::tgamma(x.evaluate(), pol);
    return {x, value, value * detail::polygamma_imp(0, x.evaluate(), pol)};
}
template<typename RealType, size_t N, typename Policy, typename Lanczos>
rvar<RealType, N> tgammap1m1_imp(rvar<RealType, N> x, const Policy &pol, const Lanczos &)
{
    const rvar_t<RealType, N - 1> value = BOOST_MATH_NAMESPACE::tgamma1pm1(x.evaluate(), pol);
    const rvar_t<RealType, N - 1> xp1   = x.evaluate() + static_cast<RealType>(1);
    return {x, value, (value + static_cast<RealType>(1)) * detail::polygamma_imp(0, xp1, pol)};
}
template<typename RealType, size_t N, typename Policy, typename Lanczos>
rvar<RealType, N> lgamma_imp(rvar<RealType, N> x, const Policy &pol, const Lanczos &, int *sign = nullptr)
{
    const rvar_t<RealType, N - 1> value = BOOST_MATH_NAMESPACE::lgamma(x.evaluate(), sign, pol);
    return {x, value, detail::polygamma_imp(0, x.evaluate(), pol)};
}
/* Q(a, x) for integer and half-integer a. The scalar version uses a only to count terms. Here the
 * recurrence Q(a + 1, x) = Q(a, x) + x^a e^-x / Gamma(a + 1) starts from d = a - floor(a), which is
 * 0 or 1/2 but still varies with a. */
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> finite_gamma_q(rvar<RealType, N> a, rvar<RealType, N> x, const Policy &pol, rvar<RealType, N> *pderivative = nullptr)
{
    using var = rvar<RealType, N>;
    const int n    = static_cast<int>(a);
    const var d    = a - static_cast<RealType>(n);
    const var dp1  = d + static_cast<RealType>(1);
    var       term = pow(x, d) * exp(-x) / BOOST_MATH_NAMESPACE::tgamma(dp1, pol);
    var       sum  = term * d * BOOST_MATH_NAMESPACE::detail::upper_gamma_fraction(d, x, policies::get_epsilon<var, Policy>(), pol);
    for (int k = 0; k < n; ++k) {
        sum += term;
        term *= x / (dp1 + static_cast<RealType>(k));
    }
    if (pderivative)
        *pderivative = term * a;
    return sum;
}
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> finite_half_gamma_q(rvar<RealType, N> a, rvar<RealType, N> x, rvar<RealType, N> *pderivative, const Policy &pol)
{
    return finite_gamma_q(a, x, pol, pderivative);
}
// The scalar algorithms overload on undefined_lanczos, which would otherwise be ambiguous.
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> gamma_imp(rvar<RealType, N> x, const Policy &pol, const lanczos::undefined_lanczos &)
{
    return gamma_imp(x, pol, 0);
}
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> tgammap1m1_imp(rvar<RealType, N> x, const Policy &pol, const lanczos::undefined_lanczos &)
{
    return tgammap1m1_imp(x, pol, 0);
}
template<typename RealType, size_t N, typename Policy>
rvar<RealType, N> lgamma_imp(rvar<RealType, N> x, const Policy &pol, const lanczos::undefined_lanczos &, int *sign = nullptr)
{
    return lgamma_imp(x, pol, 0, sign);
}
} // namespace reverse_mode
} // namespace differentiation

namespace tools {
// Special functions called with an expression work on the variable it evaluates to.
template<typename E>
struct evaluated_type<E, std::enable_if_t<differentiation::reverse_mode::detail::is_expression<E>::value>>
{
    using type = differentiation::reverse_mode::rvar<typename E::value_type, E::order_v>;
};
template<typename RealType, size_t DerivativeOrder>
struct has_derivative<differentiation::reverse_mode::rvar<RealType, DerivativeOrder>> : std::true_type
{};
} // namespace tools
BOOST_MATH_NAMESPACE_END
namespace std {

// copied from forward mode
template<typename RealType, size_t DerivativeOrder>
class numeric_limits<BOOST_MATH_NAMESPACE::differentiation::reverse_mode::rvar<RealType, DerivativeOrder>>
    : public numeric_limits<typename BOOST_MATH_NAMESPACE::differentiation::reverse_mode::
                                rvar<RealType, DerivativeOrder>::value_type>
{};
} // namespace std
#endif
