/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software Foundation
    59 Temple Place, Suite 330, Boston, MA, 02111-1307, USA
*/

/* P5 string building (M15, wave 3 team D).
 *
 * Text that the print modules build (file names, labels, headers) is
 * assembled in std::string. Number formatting stays printf-style: the
 * bytes of every formatted number must remain identical to the frozen C
 * line, and printf formats are the contract. tn::format produces exactly
 * the bytes snprintf would produce for the same format and arguments.
 *
 * Header-only; include after tochnog.h or on its own. See
 * ProjectDocs/manual-developer/string_building.md for the rules and for
 * the buffers that stay char[] (print state, P3.7).
 */
#ifndef TN_FORMAT_H
#define TN_FORMAT_H

#include <cstdarg>
#include <cstdio>
#include <string>

namespace tn {

// Format fmt with printf semantics into a std::string. The result is
// byte-identical to snprintf into a sufficiently large buffer: same
// digits, widths, signs and locale ("C" at run time). No C++ stream
// formatting is involved.
inline __attribute__((format(printf, 1, 2)))
std::string format( const char *fmt, ... )
{
  va_list ap, ap2;
  va_start( ap, fmt );
  va_copy( ap2, ap );
  const int n = std::vsnprintf( nullptr, 0, fmt, ap );
  va_end( ap );
  std::string s;
  if ( n > 0 ) {
    s.resize( static_cast<size_t>( n ) );
    // C++17 strings are contiguous and carry the terminating '\0' at
    // s[size()], so n+1 bytes fit exactly.
    std::vsnprintf( &s[0], static_cast<size_t>( n ) + 1, fmt, ap2 );
  }
  va_end( ap2 );
  return s;
}

// Reproduce the truncation of snprintf(buf, cap, ...): at most cap-1
// characters plus the terminator. Use where the replaced call formatted
// into a fixed char[cap] and the truncation is observable behavior.
inline std::string capped( std::string s, size_t cap )
{
  if ( cap > 0 && s.size() >= cap ) s.resize( cap - 1 );
  return s;
}

// std::string equivalent of long_to_a(n, buf) (miscel.cc). That helper
// narrows n to int before printing the digits, so the exact replacement
// is "%d" of (int)n, NOT "%ld" of n. Identical for every value where
// long_to_a has defined behavior (the narrowed int is not INT_MIN, whose
// negation overflows in the original). Callers pass record indices and
// counters, far inside that range.
inline std::string legacy_long_to_a( long int n )
{
  return format( "%d", static_cast<int>( n ) );
}

// std::string equivalent of string_shorten(s, length) (math.cc): truncate
// to length characters only when the string is strictly longer; shorter
// and equal-length strings stay unchanged.
inline void shorten( std::string &s, long int length )
{
  if ( length >= 0 && s.size() > static_cast<size_t>( length ) )
    s.resize( static_cast<size_t>( length ) );
}

}  // namespace tn

#endif  // TN_FORMAT_H