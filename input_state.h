#ifndef TN_INPUT_STATE_H
#define TN_INPUT_STATE_H

#include "tochnog.h"
#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace tn {

struct InputState {
  static constexpr long int define_count = 200;
  static constexpr long int arithmetic_count = 500;
  static constexpr long int string_count = 800;
  int counter_a = 0, counter_b = 0, counter_c = 0, counter_d = 0;
  long int reading_define = 0, using_define = 0, idefine = 0, ndefine = 0, istring = 0;
  long int define_nstring[define_count] = {};
  std::ifstream include_file_stream;
  long int include_reading = 0, input_abaqus_switch_global = 0;
  std::unique_ptr<char[]> define_word_storage[define_count];
  char *define_words[define_count] = {};
  std::vector<std::string> define_strings[define_count];
  long int reading_arithmetic = 0, using_arithmetic = 0, iarithmetic = 0, narithmetic = 0;
  long int using_if = 0, using_if_not = 0;
  double arithmetic_values[arithmetic_count] = {};
  std::unique_ptr<char[]> arithmetic_word_storage[arithmetic_count];
  char *arithmetic_words[arithmetic_count] = {};
  char saved_first_value[MCHAR] = {};
  long int has_saved_first_value = 0;
  long int mrange_limit = MRANGE, mrange_given = 0, mrange_run_limit = 0;
  long int mstring_limit = string_count-1, mstring_given = 0;
};

} // namespace tn
#endif
