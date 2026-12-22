/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
*/

#ifndef DB_RECORDS_H
#define DB_RECORDS_H

#include "tochnog.h"

// Internal interface between the storage engine and its record definitions.
extern long int type[MDAT];
extern char name[MDAT][MCHAR];
extern long int external[MDAT];
extern long int data_length[MDAT];
extern long int fixed_length[MDAT];
extern long int data_class[MDAT];
extern long int data_required[MDAT];
extern long int print_only[MDAT];
extern long int version_all[MDAT];
extern long int no_index[MDAT];
extern long int variable_length[MDAT];

void db_records_initialize( long int dof_type[], long int dof_label[] );

#endif
