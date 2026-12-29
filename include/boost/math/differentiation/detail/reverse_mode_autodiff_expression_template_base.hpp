//           Copyright Maksym Zhelyeznyakov 2025-2026.
// Distributed under the Boost Software License, Version 1.0.
//      (See accompanying file LICENSE_1_0.txt or copy at
//           https://www.boost.org/LICENSE_1_0.txt)

#ifndef REVERSE_MODE_AUTODIFF_EXPRESSION_TEMPLATE_BASE_HPP
#define REVERSE_MODE_AUTODIFF_EXPRESSION_TEMPLATE_BASE_HPP
#ifndef BOOST_MATH_BUILD_MODULE
#include <cstddef>
#include <type_traits>
#include <utility>
#endif
#include <boost/math/tools/config.hpp>

// clang does not inline the propagation through an expression by itself; forcing it slows gcc down
#ifdef __clang__
#define BOOST_MATH_RVAR_INLINE BOOST_MATH_FORCEINLINE
#else
#define BOOST_MATH_RVAR_INLINE
#endif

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

template<typename RealType, size_t DerivativeOrder, typename ARG, typename ConcreteUnaryOperation>

struct abstract_unary_expression;

template<typename RealType, size_t DerivativeOrder>
class gradient_node; // forward declaration for tape

namespace detail {
template<typename T>
struct unrecorded;

// Base of the expressions whose derivatives do not read the value v: it is not evaluated for them.
struct unread_value
{};
// Base of the expressions whose partials are constant: their operands are not evaluated again either.
struct constant_partials : unread_value
{};
// Base of the unary expressions whose derivative reads only the value v.
struct value_partials
{};
template<typename T, typename E>
T operand_value(std::false_type, const E &operand)
{
    return operand.evaluate();
}
template<typename T, typename E>
T operand_value(std::true_type, const E &)
{
    return unrecorded<T>::make();
}

template<typename...>
using void_t = void;
// Check if T has a 'value_type' alias
template<typename T, typename Enable = void>
struct has_value_type : std::false_type
{};
template<typename T>
struct has_value_type<T, void_t<typename T::value_type>> : std::true_type
{};
template<typename T, typename Enable = void>
struct has_binary_sub_types : std::false_type
{};
template<typename T>
struct has_binary_sub_types<T, void_t<typename T::lhs_type, typename T::rhs_type>> : std::true_type
{};
template<typename T, typename Enable = void>
struct has_unary_sub_type : std::false_type
{};
template<typename T>
struct has_unary_sub_type<T, void_t<typename T::arg_type>> : std::true_type
{};

template<typename T, size_t order, typename Enable = void>
struct count_rvar_impl
{
    static constexpr std::size_t value = 0;
};
template<typename RealType, size_t DerivativeOrder>
struct count_rvar_impl<rvar<RealType, DerivativeOrder>, DerivativeOrder>
{
    static constexpr std::size_t value = 1;
};

template<typename RealType, std::size_t DerivativeOrder>
struct count_rvar_impl<
    RealType,
    DerivativeOrder,
    std::enable_if_t<has_binary_sub_types<RealType>::value
                     && !std::is_same<RealType, rvar<typename RealType::value_type, DerivativeOrder>>::value
                     && !has_unary_sub_type<RealType>::value>>
{
    static constexpr std::size_t value
        = count_rvar_impl<typename RealType::lhs_type, DerivativeOrder>::value
          + count_rvar_impl<typename RealType::rhs_type, DerivativeOrder>::value;
};

template<typename RealType, size_t DerivativeOrder>
struct count_rvar_impl<
    RealType,
    DerivativeOrder,
    typename std::enable_if_t<
        has_unary_sub_type<RealType>::value
        && !std::is_same<RealType, rvar<typename RealType::value_type, DerivativeOrder>>::value
        && !has_binary_sub_types<RealType>::value>>
{
    static constexpr std::size_t value
        = count_rvar_impl<typename RealType::arg_type, DerivativeOrder>::value;
};
template<typename RealType, size_t DerivativeOrder>
BOOST_MATH_INLINE_CONSTEXPR std::size_t count_rvars = detail::count_rvar_impl<RealType, DerivativeOrder>::value;

// expression has no common empty base: it would misalign nested operands, whose copies then stall
template<typename RealType, size_t DerivativeOrder, class E>
std::true_type  test_expression(const expression<RealType, DerivativeOrder, E> *);
std::false_type test_expression(const void *);
template<typename T>
struct is_expression
    : decltype(test_expression(static_cast<typename std::decay<T>::type *>(nullptr)))
{};

template<typename RealType, size_t N>
struct rvar_type_impl
{
    using type = rvar<RealType, N>;
};

template<typename RealType>
struct rvar_type_impl<RealType, 0>
{
    using type = RealType;
};

} // namespace detail

template<typename T, size_t N>
using rvar_t = typename detail::rvar_type_impl<T, N>::type;

template<typename RealType, size_t DerivativeOrder, class DerivedExpression>
struct expression
{
    /* @brief
   * base expression class
   * */

    using value_type                = RealType;
    static constexpr size_t order_v = DerivativeOrder;
    using derived_type              = DerivedExpression;

    static constexpr size_t num_literals = 0;
    using inner_t                        = rvar_t<RealType, DerivativeOrder - 1>;
    inner_t evaluate() const { return static_cast<const DerivedExpression *>(this)->evaluate(); }

    template<size_t arg_index>
    BOOST_MATH_RVAR_INLINE void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        return static_cast<const DerivedExpression *>(this)->template propagatex<arg_index>(node,
                                                                                            adj);
    }
};

template<typename RealType,
         size_t DerivativeOrder,
         typename LHS,
         typename RHS,
         typename ConcreteBinaryOperation>
struct abstract_binary_expression
    : public expression<
          RealType,
          DerivativeOrder,
          abstract_binary_expression<RealType, DerivativeOrder, LHS, RHS, ConcreteBinaryOperation>>
{
    using lhs_type   = LHS;
    using rhs_type   = RHS;
    using value_type = RealType;
    using inner_t    = rvar_t<RealType, DerivativeOrder - 1>;
    const lhs_type lhs;
    const rhs_type rhs;

    explicit abstract_binary_expression(
        const expression<RealType, DerivativeOrder, LHS> &left_hand_expr,
        const expression<RealType, DerivativeOrder, RHS> &right_hand_expr)
        : lhs(static_cast<const LHS &>(left_hand_expr))
        , rhs(static_cast<const RHS &>(right_hand_expr)){};
    // member by member: a block copy stalls on operands that were just stored
    abstract_binary_expression(const abstract_binary_expression &other) : lhs(other.lhs), rhs(other.rhs) {}

    inner_t evaluate() const
    {
        return static_cast<const ConcreteBinaryOperation *>(this)->evaluate();
    };

    template<size_t arg_index>
    BOOST_MATH_RVAR_INLINE void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        constexpr std::is_base_of<detail::constant_partials, ConcreteBinaryOperation> constant_partials{};
        constexpr std::is_base_of<detail::unread_value, ConcreteBinaryOperation>      unread_value{};

        const inner_t lv        = detail::operand_value<inner_t>(constant_partials, lhs);
        const inner_t rv        = detail::operand_value<inner_t>(constant_partials, rhs);
        const inner_t v         = detail::operand_value<inner_t>(unread_value, *this);
        const inner_t partial_l = ConcreteBinaryOperation::left_derivative(lv, rv, v);
        const inner_t partial_r = ConcreteBinaryOperation::right_derivative(lv, rv, v);

        constexpr size_t num_lhs_args = detail::count_rvars<LHS, DerivativeOrder>;
        constexpr size_t num_rhs_args = detail::count_rvars<RHS, DerivativeOrder>;

        propagate_lhs<num_lhs_args, arg_index>(node, detail::unrecorded<inner_t>::chain_product(adj, partial_l));
        propagate_rhs<num_rhs_args, arg_index + num_lhs_args>(node, detail::unrecorded<inner_t>::chain_product(adj, partial_r));
    }

private:
    /* everything here just emulates c++17 if constexpr */

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args > 0), int>::type = 0>
    BOOST_MATH_RVAR_INLINE void propagate_lhs(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        lhs.template propagatex<arg_index_>(node, adj);
    }

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args == 0), int>::type = 0>
    BOOST_MATH_RVAR_INLINE void propagate_lhs(gradient_node<RealType, DerivativeOrder> *, inner_t) const
    {}

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args > 0), int>::type = 0>
    BOOST_MATH_RVAR_INLINE void propagate_rhs(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        rhs.template propagatex<arg_index_>(node, adj);
    }

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args == 0), int>::type = 0>
    BOOST_MATH_RVAR_INLINE void propagate_rhs(gradient_node<RealType, DerivativeOrder> *, inner_t) const
    {}
};
template<typename RealType, size_t DerivativeOrder, typename ARG, typename ConcreteUnaryOperation>

struct abstract_unary_expression
    : public expression<
          RealType,
          DerivativeOrder,
          abstract_unary_expression<RealType, DerivativeOrder, ARG, ConcreteUnaryOperation>>
{
    using arg_type   = ARG;
    using value_type = RealType;
    using inner_t    = rvar_t<RealType, DerivativeOrder - 1>;
    const arg_type arg;
    const RealType constant;
    explicit abstract_unary_expression(const expression<RealType, DerivativeOrder, ARG> &arg_expr,
                                       const RealType                                   &constant)
        : arg(static_cast<const ARG &>(arg_expr))
        , constant(constant){};
    abstract_unary_expression(const abstract_unary_expression &other) : arg(other.arg), constant(other.constant) {}
    inner_t evaluate() const
    {
        return static_cast<const ConcreteUnaryOperation *>(this)->evaluate();
    };

    template<size_t arg_index>
    BOOST_MATH_RVAR_INLINE void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        constexpr std::is_base_of<detail::constant_partials, ConcreteUnaryOperation> constant_partials{};
        constexpr std::is_base_of<detail::unread_value, ConcreteUnaryOperation>      unread_value{};

        inner_t argv        = detail::operand_value<inner_t>(constant_partials, arg);
        inner_t v           = detail::operand_value<inner_t>(unread_value, *this);
        inner_t partial_arg = ConcreteUnaryOperation::derivative(argv, v, constant);

        arg.template propagatex<arg_index>(node, detail::unrecorded<inner_t>::chain_product(adj, partial_arg));
    }
};

namespace detail {
// An operand whose value is known.
template<typename RealType, size_t DerivativeOrder>
struct evaluated : public expression<RealType, DerivativeOrder, evaluated<RealType, DerivativeOrder>>
{
    const rvar_t<RealType, DerivativeOrder - 1> &value;
    explicit evaluated(const rvar_t<RealType, DerivativeOrder - 1> &v) : value(v) {}
    const rvar_t<RealType, DerivativeOrder - 1> &evaluate() const { return value; }
};

template<typename T, size_t N, typename>
using evaluated_t = evaluated<T, N>;

// The value of the expression e, from its operands' values if the operation is one of this library.
template<typename Operation, bool = std::is_base_of<unread_value, Operation>::value || std::is_base_of<value_partials, Operation>::value>
struct value_of
{
    template<typename E, typename... Operands>
    static auto get(const E &e, const Operands &...) { return e.evaluate(); }
};
template<template<typename, size_t, typename...> class Operation, typename T, size_t N, typename... Args>
struct value_of<Operation<T, N, Args...>, true>
{
    using on_values = Operation<T, N, evaluated_t<T, N, Args>...>;
    template<typename E, typename... Operands>
    static auto get(const E &, const Operands &...operands) { return on_values(operands...).evaluate(); }
};

// The values of all nodes of the expression E, each computed once, for the time of one assignment.
template<typename E>
struct evaluation
{
    decltype(std::declval<const E &>().evaluate()) value;
    explicit evaluation(const E &e) : value(e.evaluate()) {}
    template<size_t arg_index, typename Node, typename Adjoint>
    BOOST_MATH_RVAR_INLINE void propagate(const E &e, Node *node, const Adjoint &adj) const
    {
        propagate<arg_index>(std::integral_constant<bool, (count_rvars<E, E::order_v> > 0)>{}, e, node, adj);
    }

private:
    template<size_t arg_index, typename Node, typename Adjoint>
    static BOOST_MATH_RVAR_INLINE void propagate(std::true_type, const E &e, Node *node, const Adjoint &adj)
    {
        e.template propagatex<arg_index>(node, adj);
    }
    template<size_t, typename Node, typename Adjoint>
    static void propagate(std::false_type, const E &, Node *, const Adjoint &) {}
};
template<typename RealType, size_t DerivativeOrder, typename ARG, typename Operation>
struct evaluation<abstract_unary_expression<RealType, DerivativeOrder, ARG, Operation>>
{
    using E       = abstract_unary_expression<RealType, DerivativeOrder, ARG, Operation>;
    using inner_t = typename E::inner_t;
    const evaluation<ARG> arg;
    const inner_t         value;
    BOOST_MATH_RVAR_INLINE explicit evaluation(const E &e) : arg(e.arg), value(value_of<Operation>::get(e, evaluated<RealType, DerivativeOrder>(arg.value), e.constant)) {}
    template<size_t arg_index, typename Node>
    BOOST_MATH_RVAR_INLINE void propagate(const E &e, Node *node, const inner_t &adj) const
    {
        const inner_t partial = Operation::derivative(arg.value, value, e.constant);
        arg.template propagate<arg_index>(e.arg, node, unrecorded<inner_t>::chain_product(adj, partial));
    }
};
template<typename RealType, size_t DerivativeOrder, typename LHS, typename RHS, typename Operation>
struct evaluation<abstract_binary_expression<RealType, DerivativeOrder, LHS, RHS, Operation>>
{
    using E       = abstract_binary_expression<RealType, DerivativeOrder, LHS, RHS, Operation>;
    using inner_t = typename E::inner_t;
    const evaluation<LHS> lhs;
    const evaluation<RHS> rhs;
    const inner_t         value;
    using leaf = evaluated<RealType, DerivativeOrder>;
    BOOST_MATH_RVAR_INLINE explicit evaluation(const E &e)
        : lhs(e.lhs), rhs(e.rhs), value(value_of<Operation>::get(e, leaf(lhs.value), leaf(rhs.value)))
    {}
    template<size_t arg_index, typename Node>
    BOOST_MATH_RVAR_INLINE void propagate(const E &e, Node *node, const inner_t &adj) const
    {
        const inner_t partial_l = Operation::left_derivative(lhs.value, rhs.value, value);
        const inner_t partial_r = Operation::right_derivative(lhs.value, rhs.value, value);
        lhs.template propagate<arg_index>(e.lhs, node, unrecorded<inner_t>::chain_product(adj, partial_l));
        rhs.template propagate<arg_index + count_rvars<LHS, DerivativeOrder>>(e.rhs, node, unrecorded<inner_t>::chain_product(adj, partial_r));
    }
};
} // namespace detail
} // namespace reverse_mode
} // namespace differentiation
BOOST_MATH_NAMESPACE_END
#undef BOOST_MATH_RVAR_INLINE

#endif // REVERSE_MODE_AUTODIFF_EXPRESSION_TEMPLATE_BASE_HPP
