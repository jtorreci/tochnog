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

/* P6 console output sink (M15, wave 2 team B).
 *
 * Every console write goes through this sink. By default it writes to the
 * process stdout exactly as the former std::cout / printf writes did, with
 * the same formatting, flushing and interleaving. An embedding host (M19
 * Python) redirects it to a buffer or callback and restores it afterwards.
 *
 * This header is C-compatible: the C sources (so_suplu.c, hypo.c) include it
 * and call tn_out_printf / tn_out_flush; the C++ sink API is only visible to
 * C++ translation units. File output (.dbs, .flavia, .vtk, ...) does NOT go
 * through the sink and stays on its own FILE*.
 */
#ifndef TN_OUTPUT_H
#define TN_OUTPUT_H

#include <stdarg.h>

#ifdef __cplusplus
#include <iostream>
#include <streambuf>

namespace tn {

// The single console output stream. Default: std::cout, kept synchronised
// with stdio so the observable order and flushing are unchanged.
std::ostream& out();

// Redirect the console sink to a caller-owned streambuf (a string buffer, a
// file buffer, or a custom callback buffer). Returns the previous streambuf
// so the caller can restore it. The sink does not take ownership of buf.
std::streambuf* set_out_buffer( std::streambuf *buf );

// The streambuf the console sink currently writes to.
std::streambuf* out_buffer();

// Restore the default stdout sink.
void reset_out();

}  // namespace tn

extern "C" {
#endif

/* C-callable console output through the sink. Format strings are printf-style
 * and unchanged. In default mode these write to stdout exactly like printf /
 * fflush; when the sink is redirected they write to the same target as
 * tn::out(), preserving the interleaving of C and C++ writes. */
int tn_out_printf( const char *fmt, ... );
int tn_out_vprintf( const char *fmt, va_list ap );
void tn_out_flush( void );

#ifdef __cplusplus
}
#endif

#endif /* TN_OUTPUT_H */