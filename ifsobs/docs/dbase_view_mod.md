

# abstract_dbase_view


## Description
 Encapsulates observational data from a database assuming an ODB-like data model e.g. ODB-types and schema (<column_name>@<table_name>)


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
handle               |integer(kind=jpin)   |scalar               |                     | View handle         
view_name            |character(len=strlen)|scalar               |                     | Name of the view e.g. name of the SQL query which generated it, or table name
primary_key          |character(len=strlen)|scalar               |                     | Name of primary key column
data                 |real(kind=jprl)      |2d array             |allocatable          | Data cast as floating point values [rows,columns]
nrows                |integer(kind=jpin)   |scalar               |                     | Number of rows      
ncols                |integer(kind=jpin)   |scalar               |                     | Number of columns   
columns              |type(column)         |1d array             |allocatable          | Array of column objects (containing column meta-data and potentially data)
ntables              |integer(kind=jpin)   |scalar               |                     | Number of distinct tables that have columns in this view
tables               |character(len=strlen)|1d array             |allocatable          | Array of names of distinct tables, for which there are columns in this view
nreports             |integer(kind=jpin)   |scalar               |                     | Number of reports (as identified by primary_key)
max_datum_per_report |integer(kind=jpin)   |scalar               |                     | Maximum number of datum in any single report
report_number        |integer(kind=jpin)   |1d array             |allocatable          | Array containing which report any given row is associated with
datum_number_in_report|integer(kind=jpin)   |1d array             |allocatable          | Array containing the number of rows since the start of the current report
report_start_row     |integer(kind=jpin)   |1d array             |allocatable          | Array containing starting row for a specified report
report_end_row       |integer(kind=jpin)   |1d array             |allocatable          | Array containing ending row for a specified report



## Procedures
Name                 |Description          
---------------------|---------------------
get_nrows            | Return the number of rows in the view
set_nrows            | Set the number of rows in the view.
get_ncols            | Return the number of columns in the view
set_ncols            | Set the number of columns in the view.
get_value            | Extracts single value from %data array for the requested column, at the specified row index.
set_value            | Sets single value in the %data array for the requested row and column.
set_colnames         | Set the names of all columns in the view.
get_colnames         | Get array containing names of all columns in the view.
set_coltypes         | Set the types of all columns in the view (using type parameters in dbase_kinds_mod).
get_coltypes         | Get array describing types of all columns in the view. Types are specified using the parameters in dbase_kinds_mod.
copy_column_int      | Copies the data values from the specified column into a 1-dimensional array of integers.
copy_column_real     | Copies the data values from the specified column into a 1-dimensional array of real numbers.
get_column_index     | Returns the index of the requested column.
get_column_ptr       | Returns a pointer to the values in the column specified by colname.
postproc_columns     | Performs several post-processing tasks to populate all required members of the view with metadata about the columns.
fill_2d_int          | Populates a two-dimensional array with values from a single specified column (cast as integers), normalizled by a normalization key.
fill_2d_real         | Populates a two-dimensional real array with values from a single specified column, normalizled by a normalization key.
get_values_1d        | Copies values from a specific column of the view into an array. If optional report is specified then only the data for the i'th report will be returned Note: generic procedure accessed via %get_values()
get_values_2d        | Copies values from a specific column into an a 2d array, reshaped according to reports. Note: generic procedure accessed via %get_values()
set_values_1d        | Copies values from the supplied array into the specific column of the view. If optional report is specified then data will be copied into rows associated with the i'th report only Note: generic procedure accessed via %set_values()
set_values_2d        | Copies values from supplied 2d array into the requested column in the view. Reshaping is applied based upon report/datum. Note: generic procedure accessed via %set_values()
subset               | Creates a new view composed of a subset of rows from the original view, defined by the suppied mask.
cat                  | Concatenates data from an array of view objects into this view. If columns are not consistent, then extra columns are created as required (filled with MDI) If primary_key values are the same at the end of one view and at the beginning of the next view  then the primary_key value of the 2nd view is altered for the first report of that view. This ensures that reports can be distinguished when concatenating single report views. Note - any previous contents of the original view are destroyed.
merge                | Column-wise merge of columns from "other_view" into this view.
create_subview_for_table| Creates a new view object composed only of columns (and their data values) which belong to the requested table.
find_common_column_idx| Given two views, this routine returns the indices of columns that are in both views.
copy_common_columns_from| Copies values from supplied view into this view, for columns that are common to both views.
copy_rows_from       | Copies all rows from another view into rows in this view (defined by the supplied row mask). Provides the opposite of the functionality of %subset().
trim_mdi             | Creates a new view, with all columns that contained only missing data values removed.
trim_links           | Creates a new view, identical to this view, but with link columns (ODB_TYPE_LINKOFF, ODB_TYPE_LINKLEN) removed.
fill_mdi             | Fills a view with missing data values (appropriate to the column type)
print_summary        | Print a human-readable summary of the view, including column names, types and data statistics.
setup_report_indices | Sets up various indices related to observation reports (as identified by the primary_key) Specifically, the following attributes are set:   %nreports   %report_number(:)   %datum_number_in_report(:)   %report_start_row(:)   %report_end_row(:)   %max_datum_per_report
transfer_data_to_columns| Transfers data to column object data containers from the %data(:,:) array
transfer_data_from_columns| Transfers data from the column object data containers to the view %data(:,:) array
compress             | Compresses the data stored in this view. Note: this is only effective if data is stored within the column objects and not within the %data(:,:) array.
decompress           | Decompresses the data stored in this view.
serialize            | Serializes the view data into an array of reals. e.g. Useful for message passing.
deserialize          | Unpacks data from a real array buffer containing data produced by dbase_view%serialize() into this dbase_view object.
copy_column_meta_from| Copies column meta data from other_view into this view. If this view already has columns setup then it will abort.
reset_pk             | Resets the values in the primary_key column sequentially, starting at min_pk (default 1)
dbase_view_equal     |                     
copy_dbase_view      |                     
destroy              | Destructor: free up memory used by the view


**********************************************************************************


## Type-bound procedure details:


> ## abstract_dbase_view%get_nrows()
> **signature :     function get_nrows(this) result(nrows)**


> ### Description
>  Return the number of rows in the view


> ### Example
> ```fortran
>  
>    n = myview%get_nrows()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> nrows                |integer(kind=jpin)   |scalar               |                     |out                  |                     | Number of rows      


> **********************************************************************************


> ## abstract_dbase_view%set_nrows()
> **signature :     function set_nrows(this,nrows) result(rc)**


> ### Description
>  Set the number of rows in the view.


> ### Example
> ```fortran
>  
>    rc = myview%set_nrows(25)
> 
>   Note: If the %data array has previously been allocated then it is deallocated so that it is not inconsistent with the nrows description. 
>         If number of columns has already been specified then the data array is allocated with [nrows,ncols].
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> nrows                |integer(kind=jpin)   |scalar               |                     |in                   |                     | Number of rows      
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## abstract_dbase_view%get_ncols()
> **signature :     function get_ncols(this) result(ncols)**


> ### Description
>  Return the number of columns in the view


> ### Example
> ```fortran
>  
>    n = myview%get_ncols()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> ncols                |integer(kind=jpin)   |scalar               |                     |out                  |                     | Number of columns   


> **********************************************************************************


> ## abstract_dbase_view%set_ncols()
> **signature :     function set_ncols(this,ncols) result(rc)**


> ### Description
>  Set the number of columns in the view.


> ### Example
> ```fortran
>  
> 
>    rc = myview%set_ncols(25)
> 
>   Note: If the %data array has previously been allocated then it is deallocated so that it is not inconsistent with the ncols description. 
>         If number of rows has already been specified then the data array is allocated with [nrows,ncols].
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> ncols                |integer(kind=jpin)   |scalar               |                     |in                   |                     | Number of columns   
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## abstract_dbase_view%get_value()
> **signature :     function get_value(this,colname,row,icol) result(value)**


> ### Description
>  Extracts single value from %data array for the requested column, at the specified row index.


> ### Example
> ```fortran
>  
> 
>    Using column name:   ! WARNING: this method can be slow so don't use in performance critical loops
>       myval = myview%get_value("obsvalue@body",3)
> 
>    Using column index:  ! This method is much faster than using the column name example above.
>       idx = myview%get_column_index("obsvalue@body")   ! Get column index outside loop
>       do i=1,myview%get_nrows()
>         myval = myview%get_value("",3,icol=idx)        ! Get value of obsvalue@body using column index
>       enddo                                            ! Note: colname is ignored if icol is specified.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of column      
> row                  |integer(kind=jpin)   |scalar               |                     |in                   |                     | Row index           
> icol                 |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Column index (if already known)
> value                |real(kind=jprl)      |scalar               |                     |out                  |                     | Returned data value at requested row and column


> **********************************************************************************


> ## abstract_dbase_view%set_value()
> **signature :     function set_value(this,colname,row,value,icol) result(rc)**


> ### Description
>  Sets single value in the %data array for the requested row and column.


> ### Example
> ```fortran
>  
>    rc = myview%set_value("obsvalue@body",3,myval)
>      or
>    rc = myview%set_value("",3,myval,icol=2)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of column      
> row                  |integer(kind=jpin)   |scalar               |                     |in                   |                     | Row index           
> value                |real(kind=jprl)      |scalar               |                     |in                   |                     | Data value          
> icol                 |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Column index (if already known)
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## abstract_dbase_view%set_colnames()
> **signature :     function set_colnames(this,in_colnames) result(rc)**


> ### Description
>  Set the names of all columns in the view.


> ### Example
> ```fortran
>  
>   Note: If %ncols has previously been set and is inconsistent with the input column names, it will abort.
>         If %ncols has not been set, then it will be set here for consistency.
>  
>   allocate(colnames(4))
>   colnames(1) = "seqno@hdr"
>   colnames(2) = "lat@hdr"
>   colnames(3) = "lon@hdr"
>   colnames(4) = "obsvalue@body"
> 
>   rc = myview%set_colnames(colnames)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> in_colnames          |character(len=*)     |1d array             |                     |in                   |                     | Array of column names
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code (number of columns in view)


> **********************************************************************************


> ## abstract_dbase_view%get_colnames()
> **signature :     subroutine get_colnames(this, out_colnames)**


> ### Description
>  Get array containing names of all columns in the view.


> ### Example
> ```fortran
>  
>    call myview%get_colnames(names)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> out_colnames         |character(len=strlen)|1d array             |Allocatable          |out                  |                     | Array of column names


> **********************************************************************************


> ## abstract_dbase_view%set_coltypes()
> **signature :     function set_coltypes(this,in_coltypes) result(rc)**


> ### Description
>  Set the types of all columns in the view (using type parameters in dbase_kinds_mod).


> ### Example
> ```fortran
>  
> 
>    allocate(types(4))
> 
>    types(1) = ODB_TYPE_INT
>    types(2) = ODB_TYPE_DOUBLE
>    types(3) = ODB_TYPE_DOUBLE
>    types(4) = ODB_TYPE_DOUBLE
>  
>    rc = myview%set_coltypes(types)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> in_coltypes          |integer(kind=jpin)   |1d array             |                     |in                   |                     | Array describing types of all columns
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code (number of columns in the view)


> **********************************************************************************


> ## abstract_dbase_view%get_coltypes()
> **signature :     subroutine get_coltypes(this,out_coltypes)**


> ### Description
>  Get array describing types of all columns in the view. Types are specified using the parameters in dbase_kinds_mod.


> ### Example
> ```fortran
>  
>    types(:) = myview%get_coltypes()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> out_coltypes         |integer(kind=jpin)   |1d array             |Allocatable          |out                  |                     | Array describing column types


> **********************************************************************************


> ## abstract_dbase_view%copy_column_int()
> **signature :     function copy_column_int(this,colname) result(col_array)**


> ### Description
>  Copies the data values from the specified column into a 1-dimensional array of integers.


> ### Example
> ```fortran
>  
>     my_int_vals(:) = myview%copy_column_int("seqno@hdr")
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of column that you want to copy the values from
> col_array            |integer(kind=jpin)   |scalar               |                     |out                  |                     | Output array of values from the column (cast to integers)


> **********************************************************************************


> ## abstract_dbase_view%copy_column_real()
> **signature :     function copy_column_real(this,colname) result(col_array)**


> ### Description
>  Copies the data values from the specified column into a 1-dimensional array of real numbers.


> ### Example
> ```fortran
>  
>     my_real_vals(:) = myview%copy_column_real("obsvalue@body")
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of column that you want to copy the values from
> col_array            |real(kind=jprl)      |scalar               |                     |out                  |                     | Output array of values from the column (cast to reals)


> **********************************************************************************


> ## abstract_dbase_view%get_column_index()
> **signature :     function get_column_index(this,required_col_name) result(i)**


> ### Description
>  Returns the index of the requested column.


> ### Example
> ```fortran
>  
>    idx = myview%get_column_index("obsvalue@body")
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> required_col_name    |character(len=*)     |scalar               |                     |in                   |                     | Name of column that you want the index of
> i                    |integer(kind=jpin)   |scalar               |                     |out                  |                     | Index of requested column


> **********************************************************************************


> ## abstract_dbase_view%get_column_ptr()
> **signature :     function get_column_ptr(this,colname) result(col_array)**


> ### Description
>  Returns a pointer to the values in the column specified by colname.


> ### Example
> ```fortran
>  
>    myvals => myview%get_column_ptr("fg_depar@body")
>    print*, myvals(:)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of column to which you want a pointer
> col_array            |real(kind=jprl)      |1d array             |                     |out                  |                     | Output pointer to the array of values in the column.


> **********************************************************************************


> ## abstract_dbase_view%postproc_columns()
> **signature :     subroutine postproc_columns(this)**


> ### Description
>  Performs several post-processing tasks to populate all required members of the view with metadata about the columns.


> ### Example
> ```fortran
>  
>    call myview%postproc_columns()
> 
>    For example, the table names are extracted from the columns names and a column index hashmap may be created for faster lookups.
>    This should always be run after the columns have been defined when constructing a view object.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%fill_2d_int()
> **signature :     subroutine fill_2d_int(this,iarray,required_col_name,kmdi)**


> ### Description
>  Populates a two-dimensional array with values from a single specified column (cast as integers), normalizled by a normalization key.


> ### Example
> ```fortran
>  
>    
>    call myview%fill_2d(my_int_array(:,:),"vertco_reference_1@body")
>  
>    For example, vertco_reference_1@body may contain channel numbers from a satellite with nreports * nchannels.
>    This routine will return an array dimensioned [nreports,nchannels]. 
>    Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> iarray               |integer(kind=jpin)   |2d array             |                     |inout                |                     | Array to be filled with values from specified column (cast as integers) 
> required_col_name    |character(len=*)     |scalar               |                     |in                   |                     | Name of column from which you want to copy values
> kmdi                 |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Missing data value (if provided, overrides default)


> **********************************************************************************


> ## abstract_dbase_view%fill_2d_real()
> **signature :     subroutine fill_2d_real(this,rarray,required_col_name,rmdi)**


> ### Description
>  Populates a two-dimensional real array with values from a single specified column, normalizled by a normalization key.


> ### Example
> ```fortran
>  
>    call myview%fill_2d(my_real_array(:,:),"obsvalue@body")
>   
>    For example, obsvalue@body may contain brightness temperatures from a satellite for nreports * nchannels.
>    This routine will return an array dimensioned [nreports,nchannels]. 
>    Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> rarray               |real(kind=jprl)      |2d array             |                     |inout                |                     | Array to be filled with values from the requested column
> required_col_name    |character(len=*)     |scalar               |                     |in                   |                     | Name of column from which you want to copy values
> rmdi                 |real(kind=jprl)      |scalar               |                     |in                   |OPTIONAL             | Missing data value (if provided, overrides default)


> **********************************************************************************


> ## abstract_dbase_view%get_values_1d()
> **signature :     subroutine get_values_1d(this,colname,outarr,report)**


> ### Description
>  Copies values from a specific column of the view into an array. If optional report is specified then only the data for the i'th report will be returned Note: generic procedure accessed via %get_values()


> ### Example
> ```fortran
>  
>     real(kind=jprl)       :: lats(view%nrows)
>     call view%get_values("lat@hdr",lats)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of the column that you want to copy values from
> outarr               |real(kind=jprl)      |1d array             |                     |inout                |                     | Array to be filled with data
> report               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Optional index of the report that you want


> **********************************************************************************


> ## abstract_dbase_view%get_values_2d()
> **signature :     subroutine get_values_2d(this,colname,outarr)**


> ### Description
>  Copies values from a specific column into an a 2d array, reshaped according to reports. Note: generic procedure accessed via %get_values()


> ### Example
> ```fortran
>  
>     real(kind=jprl)       :: lats_2d(view%nreports,view%max_datum_per_report)
>     call view%get_values("lat@hdr",lats_2d)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of the column that you want to copy values from
> outarr               |real(kind=jprl)      |2d array             |                     |inout                |                     | Array to be filled with data


> **********************************************************************************


> ## abstract_dbase_view%set_values_1d()
> **signature :     subroutine set_values_1d(this,colname,inarr,report)**


> ### Description
>  Copies values from the supplied array into the specific column of the view. If optional report is specified then data will be copied into rows associated with the i'th report only Note: generic procedure accessed via %set_values()


> ### Example
> ```fortran
>  
>     real(kind=jprl)       :: lats(view%nrows)
>     call view%get_values("lat@hdr",lats)
>     lats(3) = 999.0  ! modify the data
>     call view%set_values("lat@hdr",lats)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of the column that you want to copy values to
> inarr                |real(kind=jprl)      |1d array             |                     |in                   |                     | Array that you want to copy values from
> report               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Optional index of the report that you want to modify


> **********************************************************************************


> ## abstract_dbase_view%set_values_2d()
> **signature :     subroutine set_values_2d(this,colname,inarr)**


> ### Description
>  Copies values from supplied 2d array into the requested column in the view. Reshaping is applied based upon report/datum. Note: generic procedure accessed via %set_values()


> ### Example
> ```fortran
>  
>     real(kind=jprl)       :: lats_2d(view%nreports,view%max_datum_per_report)
>     call view%get_values("lat@hdr",lats_2d)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> colname              |character(len=*)     |scalar               |                     |in                   |                     | Name of the column that you want to copy values to
> inarr                |real(kind=jprl)      |2d array             |                     |in                   |                     | Array that you want to copy values from


> **********************************************************************************


> ## abstract_dbase_view%subset()
> **signature :     subroutine subset(this,mask,subview)**


> ### Description
>  Creates a new view composed of a subset of rows from the original view, defined by the suppied mask.


> ### Example
> ```fortran
>  
> 
>    lats => view%get_column_ptr("lat@hdr")
>    mask = WHERE(lats > 35.0)
>    call myview%subset(mask,outview)
>  
>      ! outview now only contains rows where the latitude is greater than 35.0
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> mask                 |logical              |1d array             |                     |in                   |                     | Mask describing which rows to keep (must be dimensioned 1:nrows)
> subview              |class(abstract_dbase_view)|scalar               |                     |out                  |                     | Output view consisting of subset of rows from the original view


> **********************************************************************************


> ## abstract_dbase_view%cat()
> **signature :     subroutine cat(this,viewarr)**


> ### Description
>  Concatenates data from an array of view objects into this view. If columns are not consistent, then extra columns are created as required (filled with MDI) If primary_key values are the same at the end of one view and at the beginning of the next view  then the primary_key value of the 2nd view is altered for the first report of that view. This ensures that reports can be distinguished when concatenating single report views. Note - any previous contents of the original view are destroyed.


> ### Example
> ```fortran
>  
>    call view%cat(myviewarr)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> viewarr              |type(dbase_view)     |1d array             |                     |inout                |                     | An array of dbase_views which you want to concatenate together


> **********************************************************************************


> ## abstract_dbase_view%merge()
> **signature :     subroutine merge(this,other_view)**


> ### Description
>  Column-wise merge of columns from "other_view" into this view.


> ### Example
> ```fortran
>  
> 
>    call view_a%merge(view_b)
>   
>    view_a now also contains columns from view_b. Note; No duplication checks are performed.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> other_view           |type(dbase_view)     |scalar               |                     |in                   |                     | View from which you want to copy the columns


> **********************************************************************************


> ## abstract_dbase_view%create_subview_for_table()
> **signature :     function create_subview_for_table(this,tablename,subview,normalise) result(rc)**


> ### Description
>  Creates a new view object composed only of columns (and their data values) which belong to the requested table.


> ### Example
> ```fortran
>  
> 
>     Suppose view_a has the following columns:   seqno@hdr,lat@hdr,lon@hdr,obsvalue@body,vertco_reference_1@body
> 
>       rc = view_a%create_subview_for_table("@body",view_b)
>  
>     view_b now contains the following columns (and their data values):  obsvalue@body, vertco_reference_1@body
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> tablename            |character(len=*)     |scalar               |                     |in                   |                     | Name of table from which you want to copy columns
> subview              |class(abstract_dbase_view)|scalar               |                     |inout                |                     | New view composed of columns and data from the requested table
> normalise            |character(len=*)     |scalar               |                     |in                   |OPTIONAL             | Name of column used as normalization key. If provided, view is normalized.
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code : number of columns in the newly created view


> **********************************************************************************


> ## abstract_dbase_view%find_common_column_idx()
> **signature :     subroutine find_common_column_idx(this_view,from_view,n_to_copy,indices_copy_from,indices_copy_to)**


> ### Description
>  Given two views, this routine returns the indices of columns that are in both views.


> ### Example
> ```fortran
>  
>  
>    Suppose:
>        view_a contains:  seqno@hdr,lat@hdr,lon@hdr,obsvalue@body
>        view_b contains:  lat@hdr,lon@hdr,fg_depar@body
> 
>        The common columns are: lat@hdr and lon@hdr
> 
>        call view_a%find_common_columns_idx(view_b,n,idx_b,idx_a)
>        
>        Note: two arrays of indices are returned, one for each view.
>        In this case, the following will be returned:
>             n     = 2
>             idx_a = (1,2)
>             idx_b = (2,3)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this_view            |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> from_view            |class(abstract_dbase_view)|scalar               |                     |in                   |                     | View that you want to compare against
> n_to_copy            |integer(kind=jpin)   |scalar               |                     |out                  |                     | Number of columns that are in both views
> indices_copy_from    |integer(kind=jpin)   |1d array             |Allocatable          |out                  |                     | Indices of matching columns in from_view
> indices_copy_to      |integer(kind=jpin)   |1d array             |Allocatable          |out                  |                     | Indices of matching columns in this_view


> **********************************************************************************


> ## abstract_dbase_view%copy_common_columns_from()
> **signature :     function copy_common_columns_from(this_view,from_view,offset,nrows) result(ncols)**


> ### Description
>  Copies values from supplied view into this view, for columns that are common to both views.


> ### Example
> ```fortran
>  
>     ncols_copied = myview%copy_common_columns_from(other_view)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this_view            |class(abstract_dbase_view)|scalar               |                     |inout                |                     | View to which you are copying values
> from_view            |class(abstract_dbase_view)|scalar               |                     |in                   |                     | View from which you want to copy values
> offset               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Optionally, only values from offset are copied
> nrows                |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Optionally, only nrows (from offset) are copied
> ncols                |integer(kind=jpin)   |scalar               |                     |out                  |                     | Number of columns that are in both views


> **********************************************************************************


> ## abstract_dbase_view%copy_rows_from()
> **signature :     function copy_rows_from(this,otherview,mask) result(rc)**


> ### Description
>  Copies all rows from another view into rows in this view (defined by the supplied row mask). Provides the opposite of the functionality of %subset().


> ### Example
> ```fortran
>  
>     nrows_copied = myview%copy_rows_from(view_b,mask)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> otherview            |class(abstract_dbase_view)|scalar               |                     |in                   |                     | View from which you want to copy the rows
> mask                 |logical              |1d array             |                     |in                   |                     | Mask saying which rows in this view you want to copy to 
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Number of copied rows 


> **********************************************************************************


> ## abstract_dbase_view%trim_mdi()
> **signature :     subroutine trim_mdi(this,outview)**


> ### Description
>  Creates a new view, with all columns that contained only missing data values removed.


> ### Example
> ```fortran
>  
>     call myview%fill_mdi()
>     obsvalues => myview%get_colummn_ptr("obsvalue@body")
>     obsvalues(:) = 273.15
> 
>     call myview%trim_mdi(new_view)
>     ! new_view only contains a single column (as this was the only one that contained data)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> outview              |class(abstract_dbase_view)|scalar               |                     |out                  |                     | Output view containing data for columns that were not MDI


> **********************************************************************************


> ## abstract_dbase_view%trim_links()
> **signature :     subroutine trim_links(this,outview)**


> ### Description
>  Creates a new view, identical to this view, but with link columns (ODB_TYPE_LINKOFF, ODB_TYPE_LINKLEN) removed.


> ### Example
> ```fortran
>  
>    call myview%trim_links(new_view)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> outview              |class(abstract_dbase_view)|scalar               |                     |out                  |                     | Output view containg all data from "this" except link columns


> **********************************************************************************


> ## abstract_dbase_view%fill_mdi()
> **signature :     subroutine fill_mdi(this)**


> ### Description
>  Fills a view with missing data values (appropriate to the column type)


> ### Example
> ```fortran
>  
>    call myview%fill_mdi()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%print_summary()
> **signature :     subroutine print_summary(this, only_header)**


> ### Description
>  Print a human-readable summary of the view, including column names, types and data statistics.


> ### Example
> ```fortran
>  
>    call myview%print_summary()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> only_header          |logical              |scalar               |                     |in                   |OPTIONAL             |                     


> **********************************************************************************


> ## abstract_dbase_view%setup_report_indices()
> **signature :     subroutine setup_report_indices(this)**


> ### Description
>  Sets up various indices related to observation reports (as identified by the primary_key) Specifically, the following attributes are set:   %nreports   %report_number(:)   %datum_number_in_report(:)   %report_start_row(:)   %report_end_row(:)   %max_datum_per_report


> ### Example
> ```fortran
>  
>    call myview%setup_report_indicies()
>    ! Now you can use myview%nreports , %datum_number_in_report(:), %report_number(:), %report_start_row(:), %report_end_row(:)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%transfer_data_to_columns()
> **signature :     subroutine transfer_data_to_columns(this)**


> ### Description
>  Transfers data to column object data containers from the %data(:,:) array


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%transfer_data_from_columns()
> **signature :     subroutine transfer_data_from_columns(this)**


> ### Description
>  Transfers data from the column object data containers to the view %data(:,:) array


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%compress()
> **signature :     subroutine compress_dbase_view(this)**


> ### Description
>  Compresses the data stored in this view. Note: this is only effective if data is stored within the column objects and not within the %data(:,:) array.


> ### Example
> ```fortran
>  
>     call myview%compress()
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%decompress()
> **signature :    subroutine decompress_dbase_view(this)**


> ### Description
>  Decompresses the data stored in this view.


> ### Example
> ```fortran
>  
>     call myview%decompress()
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%serialize()
> **signature :    function serialize_dbase_view(this) result(zbuf)**


> ### Description
>  Serializes the view data into an array of reals. e.g. Useful for message passing.


> ### Example
> ```fortran
>  
>     myarr = myview%serialize()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> zbuf                 |real(kind=jprl)      |1d array             |Allocatable          |out                  |                     | View data packed into an array of reals


> **********************************************************************************


> ## abstract_dbase_view%deserialize()
> **signature :    function deserialize_dbase_view(this,zbuf,only_header) result(rc)**


> ### Description
>  Unpacks data from a real array buffer containing data produced by dbase_view%serialize() into this dbase_view object.


> ### Example
> ```fortran
>  
>    z = input_view%serialize()
>    nrows = output_view%deserialize(z)
>      ! output_view is now a copy of input_view
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> zbuf                 |real(kind=jprl)      |1d array             |Allocatable          |in                   |                     | Array of reals that contain packed view data
> only_header          |logical              |scalar               |                     |in                   |OPTIONAL             | If True does not unpack data sections 
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code (nrows in view)


> **********************************************************************************


> ## abstract_dbase_view%copy_column_meta_from()
> **signature :    subroutine copy_column_meta_from(this,other_view)**


> ### Description
>  Copies column meta data from other_view into this view. If this view already has columns setup then it will abort.


> ### Example
> ```fortran
>  
>       call new_view%copy_column_meta_from(old_view)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> other_view           |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%reset_pk()
> **signature :     subroutine reset_pk(this, min_pk)**


> ### Description
>  Resets the values in the primary_key column sequentially, starting at min_pk (default 1)


> ### Example
> ```fortran
>  
>     call myview%reset_pk()
>      or
>     call myview%reset_pk(min_pk=200)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     
> min_pk               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             |                     


> **********************************************************************************


> ## abstract_dbase_view%dbase_view_equal()
> **signature :     function dbase_view_equal(this,other)**


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> other                |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     
> dbase_view_equal     |logical              |scalar               |                     |out                  |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%copy_dbase_view()
> **signature :     subroutine copy_dbase_view(copy_to_this,this)**


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> copy_to_this         |class(abstract_dbase_view)|scalar               |                     |out                  |                     |                     
> this                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     |                     


> **********************************************************************************


> ## abstract_dbase_view%destroy()
> **signature :     subroutine destroy_dbase_view(this)**


> ### Description
>  Destructor: free up memory used by the view


> ### Example
> ```fortran
>  
>       call myview%destroy()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     |                     


> **********************************************************************************
