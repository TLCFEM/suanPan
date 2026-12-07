/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/

#include "utility.h"

unsigned long long suanpan::binomial(unsigned long long n, unsigned long long k) {
    auto c = 1llu;

    if(k > n - k) k = n - k;

    for(auto i = 1llu; i <= k; i++, n--) {
        if(c / i > std::numeric_limits<unsigned long long>::max() / n) return 0llu;

        c = c / i * n + c % i * n / i;
    }

    return c;
}

char suanpan::to_upper(const char U) { return static_cast<char>(std::toupper(static_cast<int>(U))); }

char suanpan::to_lower(const char L) { return static_cast<char>(std::tolower(static_cast<int>(L))); }

void suanpan::to_upper(std::string& U) {
    std::ranges::for_each(U, [](char& C) { C = static_cast<char>(std::toupper(static_cast<int>(C))); });
}

void suanpan::to_lower(std::string& U) {
    std::ranges::for_each(U, [](char& C) { C = static_cast<char>(std::tolower(static_cast<int>(C))); });
}

std::string suanpan::to_upper(const std::string& U) {
    std::string C(U);
    to_upper(C);
    return C;
}

std::string suanpan::to_lower(const std::string& U) {
    std::string C(U);
    to_lower(C);
    return C;
}

std::string suanpan::to_upper(std::string&& U) {
    to_upper(U);
    return std::move(U);
}

std::string suanpan::to_lower(std::string&& U) {
    to_lower(U);
    return std::move(U);
}

std::string suanpan::to_upper(const std::string_view U) { return to_upper(std::string{U}); }

std::string suanpan::to_lower(const std::string_view U) { return to_lower(std::string{U}); }

std::vector<std::pair<std::string, unsigned>> suanpan::expression::split(const std::string_view variable_string) {
    std::vector<std::string> variable_list;
    auto I = variable_string.cbegin(), J = variable_string.cbegin();
    while(I != variable_string.cend()) {
        if('|' == *I || '"' == *I) {
            if(I != J) variable_list.emplace_back(J, I);
            J = ++I;
        }
        else ++I;
    }

    if(I != J) variable_list.emplace_back(J, I);

    if(variable_list.empty() || is_integer(variable_list.front())) return {};

    std::vector<std::pair<std::string, unsigned>> variable_size_list;
    for(const auto& variable : variable_list)
        if(is_integer(variable)) variable_size_list.back().second = std::stoi(variable);
        else variable_size_list.emplace_back(variable, 1);

    return variable_size_list;
}

namespace suanpan {
    std::istringstream& ignore_whitespace(std::istringstream& I) {
        while(true)
            if(const auto peek_value = I.peek(); is_equal(peek_value, '\t') || is_equal(peek_value, ' ')) I.ignore();
            else break;

        return I;
    }

    std::string get_remaining(std::istringstream& I) { return {std::istreambuf_iterator<char>(ignore_whitespace(I)), std::istreambuf_iterator<char>()}; }

    bool is_equal(const char A, const char B) { return tolower(static_cast<int>(A)) == tolower(static_cast<int>(B)); }

    bool is_equal(const int A, const char B) { return tolower(A) == tolower(static_cast<int>(B)); }

    bool is_equal(const std::string_view A, const std::string_view B) {
        return A.size() == B.size() && std::ranges::equal(A, B, [](const char L, const char R) { return std::tolower(static_cast<unsigned char>(L)) == std::tolower(static_cast<unsigned char>(R)); });
    }

    bool if_startswith(const std::string_view A, const std::string_view B) {
        if(A.size() < B.size()) return false;

        for(size_t i = 0; i < B.size(); ++i)
            if(std::tolower(static_cast<unsigned char>(A[i])) != std::tolower(static_cast<unsigned char>(B[i]))) return false;

        return true;
    }

    bool if_contain(const std::string& A, const char* B) { return A.find(B) != std::string::npos; }

    bool if_contain(const std::string& A, const std::string& B) { return A.find(B) != std::string::npos; }

    bool is_true(const std::string_view S) { return is_equal_any(S, "On", "True", "T", "1", "Yes", "Y"); }

    bool is_false(const std::string_view S) { return is_equal_any(S, "Off", "False", "F", "0", "No", "N"); }

    bool is_integer(const std::string& S) { return !S.empty() && std::ranges::all_of(S, isdigit); }

    double perturb(const double input, const double fraction) { return input * (1. + randu<double>() * fraction); }
} // namespace suanpan
