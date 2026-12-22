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

/* P6 console output sink (M15, wave 2 team B). See tn_output.h and
 * ProjectDocs/manual-developer/output_sink.md.
 *
 * The default console stream is std::cout itself: it is already synchronised
 * with stdio (sync_with_stdio is never disabled), tied to std::cin, and uses
 * the classic "C" locale with default formatting flags. Reusing it keeps the
 * bytes, the flushing and the interleaving with the C bridge identical to the
 * former direct cout / printf writes. Redirection swaps cout's streambuf; the
 * C bridge writes through that same streambuf so C and C++ output stay in
 * order in every mode.
 */

#include "tn_output.h"

#include <cstdio>
#include <cstdarg>
#include <vector>

namespace {

// cout's original stdio-synchronised streambuf, captured on first use (after
// all static initialisation, so std::cout is ready). The sink never owns or
// closes it; reset_out() restores it.
std::streambuf* default_out_buf()
{
  static std::streambuf *buf = std::cout.rdbuf();
  return buf;
}

}  // namespace

namespace tn {

std::ostream& out()
{
  return std::cout;
}

std::streambuf* set_out_buffer( std::streambuf *buf )
{
  default_out_buf();  // remember the default before the first swap
  return std::cout.rdbuf( buf );
}

std::streambuf* out_buffer()
{
  return std::cout.rdbuf();
}

void reset_out()
{
  std::cout.rdbuf( default_out_buf() );
}

}  // namespace tn

extern "C" int tn_out_vprintf( const char *fmt, va_list ap )
{
  // Default mode: write to stdout exactly like the former printf.
  if ( std::cout.rdbuf() == default_out_buf() )
    return vfprintf( stdout, fmt, ap );

  // Redirected mode: format, then push the bytes through the same streambuf
  // tn::out() uses, so C and C++ writes keep their observable order.
  va_list ap_copy;
  va_copy( ap_copy, ap );
  int n = vsnprintf( 0, 0, fmt, ap_copy );
  va_end( ap_copy );
  if ( n < 0 ) return n;

  std::vector<char> buf( static_cast<size_t>( n ) + 1 );
  int m = vsnprintf( buf.data(), buf.size(), fmt, ap );
  if ( m < 0 ) return m;

  std::streamsize written =
    std::cout.rdbuf()->sputn( buf.data(), static_cast<std::streamsize>( m ) );
  return static_cast<int>( written );
}

extern "C" int tn_out_printf( const char *fmt, ... )
{
  va_list ap;
  va_start( ap, fmt );
  int r = tn_out_vprintf( fmt, ap );
  va_end( ap );
  return r;
}

extern "C" void tn_out_flush( void )
{
  std::cout.rdbuf()->pubsync();
}