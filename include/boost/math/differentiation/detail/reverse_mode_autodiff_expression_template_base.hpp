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
#include <boost/math/differentiation/detail/reverse_mode_autodiff_utilities.hpp>
#include <boost/math/tools/config.hpp>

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
// Base of an operation whose value depends on nothing but its operands, and which can be constructed from others.
struct reusable_operation
{};

template<typename T>
struct unrecorded;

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
    void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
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
    void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        const inner_t lv        = lhs.evaluate();
        const inner_t rv        = rhs.evaluate();
        const inner_t v         = evaluate();
        const inner_t partial_l = ConcreteBinaryOperation::left_derivative(lv, rv, v);
        const inner_t partial_r = ConcreteBinaryOperation::right_derivative(lv, rv, v);

        constexpr size_t num_lhs_args = detail::count_rvars<LHS, DerivativeOrder>;
        constexpr size_t num_rhs_args = detail::count_rvars<RHS, DerivativeOrder>;

        propagate_lhs<num_lhs_args, arg_index>(node, adj * partial_l);
        propagate_rhs<num_rhs_args, arg_index + num_lhs_args>(node, adj * partial_r);
    }

private:
    /* everything here just emulates c++17 if constexpr */

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args > 0), int>::type = 0>
    void propagate_lhs(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        lhs.template propagatex<arg_index_>(node, adj);
    }

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args == 0), int>::type = 0>
    void propagate_lhs(gradient_node<RealType, DerivativeOrder> *, inner_t) const
    {}

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args > 0), int>::type = 0>
    void propagate_rhs(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        rhs.template propagatex<arg_index_>(node, adj);
    }

    template<std::size_t num_args,
             std::size_t arg_index_,
             typename std::enable_if<(num_args == 0), int>::type = 0>
    void propagate_rhs(gradient_node<RealType, DerivativeOrder> *, inner_t) const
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
    void propagatex(gradient_node<RealType, DerivativeOrder> *node, inner_t adj) const
    {
        inner_t argv        = arg.evaluate();
        inner_t v           = evaluate();
        inner_t partial_arg = ConcreteUnaryOperation::derivative(argv, v, constant);

        arg.template propagatex<arg_index>(node, adj * partial_arg);
    }
};

namespace detail {
// An operand whose value is known.
template<typename RealType, size_t DerivativeOrder>
struct known_operand : public expression<RealType, DerivativeOrder, known_operand<RealType, DerivativeOrder>>
{
    const rvar_t<RealType, DerivativeOrder - 1> &value;
    explicit known_operand(const rvar_t<RealType, DerivativeOrder - 1> &v) : value(v) {}
    const rvar_t<RealType, DerivativeOrder - 1> &evaluate() const { return value; }
};

template<typename T, size_t N, typename>
using known_operand_t = known_operand<T, N>;

// The value of the expression e, from its operands' values if the operation is reusable.
template<typename Operation, bool = std::is_base_of<reusable_operation, Operation>::value>
struct value_of
{
    template<typename E, typename... Operands>
    static typename E::inner_t get(const E &e, const Operands &...) { return e.evaluate(); }
};
template<template<typename, size_t, typename...> class Operation, typename T, size_t N, typename... Args>
struct value_of<Operation<T, N, Args...>, true>
{
    using on_values = Operation<T, N, known_operand_t<T, N, Args>...>;
    template<typename E, typename... Operands>
    static rvar_t<T, N - 1> get(const E &, const Operands &...operands) { return on_values(operands...).evaluate(); }
};

// The values of all nodes of the expression E, each computed once, for the time of one assignment.
template<typename E>
struct evaluation
{
    using inner_t = rvar_t<typename E::value_type, E::order_v - 1>;
    using result  = decltype(std::declval<const E &>().evaluate());
    // evaluate() may return an expression of a multiprecision type
    typename std::conditional<std::is_same<result, const inner_t &>::value, result, const inner_t>::type value;
    explicit evaluation(const E &e) : value(e.evaluate()) {}
    template<size_t arg_index, typename Node, typename Adjoint>
    void propagate(const E &e, Node *node, const Adjoint &adj) const
    {
        if_functional_dispatch<(count_rvars<E, E::order_v> > 0)>(
            [](const auto &x, Node *n, const Adjoint &a) { x.template propagatex<arg_index>(n, a); },
            [](const auto &, Node *, const Adjoint &) {}, e, node, adj);
    }
};
template<typename RealType, size_t DerivativeOrder, typename ARG, typename Operation>
struct evaluation<abstract_unary_expression<RealType, DerivativeOrder, ARG, Operation>>
{
    using E       = abstract_unary_expression<RealType, DerivativeOrder, ARG, Operation>;
    using inner_t = typename E::inner_t;
    const evaluation<ARG> arg;
    const inner_t         value;
    explicit evaluation(const E &e) : arg(e.arg), value(value_of<Operation>::get(e, known_operand<RealType, DerivativeOrder>(arg.value), e.constant)) {}
    template<size_t arg_index, typename Node>
    void propagate(const E &e, Node *node, const inner_t &adj) const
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
    using leaf = known_operand<RealType, DerivativeOrder>;
    explicit evaluation(const E &e)
        : lhs(e.lhs), rhs(e.rhs), value(value_of<Operation>::get(e, leaf(lhs.value), leaf(rhs.value)))
    {}
    template<size_t arg_index, typename Node>
    void propagate(const E &e, Node *node, const inner_t &adj) const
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

#endif // REVERSE_MODE_AUTODIFF_EXPRESSION_TEMPLATE_BASE_HPP
