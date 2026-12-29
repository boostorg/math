//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#define BOOST_TEST_MAIN
#include <boost/test/unit_test.hpp>
#include <boost/config.hpp>
#include "handle_test_result.hpp"

void expected_results()
{
   add_expected_result(".*", ".*", ".*", "(?i).*double.*", "(?i).*small.*", ".*", 10, 5);
}

BOOST_AUTO_TEST_CASE( test_main )
{
   expected_results();
   BOOST_CHECK_EQUAL(get_max_errors("double", "beta", "SMALL values").first, 10u);
   BOOST_CHECK_EQUAL(get_max_errors("double", "beta", "large values").first, 1u);
}
