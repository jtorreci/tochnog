/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
*/

#ifndef DB_STORAGE_H
#define DB_STORAGE_H

#include "tochnog.h"
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tn {

// Run-owned database values and mutable administration. Record metadata is
// intentionally absent: db_records.cc initializes the shared schema used by
// the unchanged free db_* API. The members remain public during the staged
// migration of the storage engine's free-function internals.
class Database {
 public:
  typedef std::pair<long int, long int> LongKey;

  static constexpr long int kCalculNameInput = 64;
  static constexpr long int kCalculNameCodeBase = MDAT+1;

  Database();
  void clear();
  void initialize( long int dof_type[], long int dof_label[] );

  std::vector<double> dbl_data[MDAT][MVERSION];
  std::vector<long int> int_data[MDAT][MVERSION];
  long int max_index[MDAT][MVERSION];
  long int db_read[MDAT];

  std::map<LongKey, std::vector<double> > db_long;
  std::map<LongKey, std::vector<long int> > db_long_int;

  std::unordered_map<std::string, long int> db_name_index;
  long int db_name_index_ready;

  char calcul_name_input[kCalculNameInput][MCHAR];
  long int ncalcul_name_input;
  std::vector<std::string> post_calcul_names;
  std::vector<std::string> post_calcul_names_without_extension;
};

// P3.2 has one process instance. P3.1/P3.8 will install it in RunContext;
// this function deliberately does not create implicit concurrent runs.
Database &current_database();

}  // namespace tn

#endif
