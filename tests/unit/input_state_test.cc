#include "run_context.h"
#include <cstdio>

static bool defaults(const tn::InputState &st)
{
  if (st.counter_a || st.counter_b || st.counter_c || st.counter_d ||
      st.reading_define || st.using_define || st.idefine || st.ndefine || st.istring ||
      st.include_file_stream.is_open() || st.include_reading || st.input_abaqus_switch_global ||
      st.reading_arithmetic || st.using_arithmetic || st.iarithmetic || st.narithmetic ||
      st.using_if || st.using_if_not || st.saved_first_value[0] || st.has_saved_first_value ||
      st.mrange_limit != MRANGE || st.mrange_given || st.mrange_run_limit ||
      st.mstring_limit != 799 || st.mstring_given) return false;
  for (long int i = 0; i < tn::InputState::define_count; ++i)
    if (st.define_nstring[i] || st.define_word_storage[i] || st.define_words[i] ||
        !st.define_strings[i].empty()) return false;
  for (long int i = 0; i < tn::InputState::arithmetic_count; ++i)
    if (st.arithmetic_values[i] || st.arithmetic_word_storage[i] || st.arithmetic_words[i])
      return false;
  return true;
}

static bool empty_database(const tn::Database &database)
{
  for (long int i = 0; i < MDAT; ++i) {
    if (database.db_read[i]) return false;
    for (long int version = 0; version < MVERSION; ++version)
      if (!database.dbl_data[i][version].empty() || !database.int_data[i][version].empty() ||
          database.max_index[i][version] != -1) return false;
  }
  return database.db_long.empty() && database.db_long_int.empty() &&
    database.db_name_index.empty() && !database.db_name_index_ready &&
    !database.ncalcul_name_input && database.post_calcul_names.empty() &&
    database.post_calcul_names_without_extension.empty();
}

int main()
{
  tn::RunContext first, second;
  if (!defaults(first.input) || !defaults(second.input) ||
      !empty_database(first.database) || !empty_database(second.database)) return 1;
  first.input.counter_a = 7;
  first.input.mrange_run_limit = 10;
  first.input.define_strings[0].push_back("value");
  first.input.arithmetic_values[0] = 3.0;
  first.database.dbl_data[0][0].push_back(3.0);
  if (!defaults(second.input) || !empty_database(second.database)) return 1;
  {
    tn::RunScope scope(first);
    if (&tn::current_database() != &first.database) return 1;
    {
      tn::RunScope nested(second);
      if (&tn::current_database() != &second.database) return 1;
    }
    if (&tn::current_database() != &first.database) return 1;
  }
  std::puts("input_state_test: passed");
  return 0;
}
