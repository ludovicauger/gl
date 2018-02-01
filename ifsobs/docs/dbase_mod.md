

# dbase


## Description
 Abstract DBase class:   This class provides access to database libraries and uses dbase_view objects as input/output.   Following odb1 convention, the data may (optionally) be partitioned into pools.   Other derived types (e.g. odb1_dbase, ascii_dbase, netcdf_dbase etc) implement the functions


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
filename             |character(len=long_strlen)|scalar               |                     | Location of database 
handle               |integer(kind=jpin)   |scalar               |                     | Database handle     
readonly             |logical              |scalar               |                     | Is this database in readonly mode?
primary_key          |character(len=strlen)|scalar               |                     | Name of column used as primary key
inuse                |logical              |scalar               |                     | Is this database currently being used?
npools               |integer(kind=jpin)   |scalar               |                     | Number of pools/partitions in the database
nlocal_pools         |integer(kind=jpin)   |scalar               |                     | Number of pools owned by local processor
local_pool_ids       |integer(kind=jpin)   |1d array             |allocatable          | ids of pools owned by this processor
global_pool_map      |integer(kind=jpin)   |1d array             |allocatable          | Describes which processor owns each pool in the database
procid               |integer(kind=jpin)   |scalar               |                     | id of this processor
nproc                |integer(kind=jpin)   |scalar               |                     | Number of processors in total across the parallel application



## Procedures
Name                 |Description          
---------------------|---------------------
open                 | Opens the dbase specified in filename
close                | Closes the dbase object, optionally saving any modifications.
import               | Imports data from a dbase_view object into (a single pool of) the dbase object. If the database is hierarchical then the flat view of the data provided by dbase_view object is normalized using a specified normalization key (e.g. "seqno@hdr").
export               | Exports all data from a dbase (or a pool of a database if poolno argument is provided), into a dbase_view object. If the underlying database is hierarchical, then the returned dbase_view provides a normalized view of the data.
select               | Runs an SQL query on the database, returning the results as a dbase_view object.
put                  | Inserts data from the supplied dbase_view object into the database in the rows selected by the dbase_view%view_name SQL query. Following the select(),get(),put() access pattern used in ODB.
destroy              | Destructor: frees up memory used by the dbase object.
set_npools           |                     


**********************************************************************************


## Type-bound procedure details:


> ## dbase%open()
> **signature :         function generic_open(this,filename,rw,npools) result(rc)**


> ### Description
>  Opens the dbase specified in filename


> ### Example
> ```fortran
>  
>    rc = mydb%open("myfile.odb","r")
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> filename             |character(len=*)     |scalar               |                     |in                   |                     | Name of the database you want to open
> rw                   |character(len=*)     |scalar               |                     |in                   |                     | Re/Write Mode - can be "r", "w", or "new"
> npools               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | How many pools does this database have (if pooled)
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code provided from lower level library


> **********************************************************************************


> ## dbase%close()
> **signature :         function generic_close(this,save) result(rc)**


> ### Description
>  Closes the dbase object, optionally saving any modifications.


> ### Example
> ```fortran
>  
>    rc = mydb%close()
>  
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> save                 |logical              |scalar               |                     |in                   |OPTIONAL             | Do you wish to save any modifications to the database?
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code provided from lower level library


> **********************************************************************************


> ## dbase%import()
> **signature :         function generic_import(this,view,poolno) result(rc)**


> ### Description
>  Imports data from a dbase_view object into (a single pool of) the dbase object. If the database is hierarchical then the flat view of the data provided by dbase_view object is normalized using a specified normalization key (e.g. "seqno@hdr").


> ### Example
> ```fortran
>  
>    rc = mydb%import(myview,poolno=3)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> view                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     | Data to be inserted into the dbase
> poolno               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Pool/partition id into which to insert the data
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## dbase%export()
> **signature :         function generic_export(this,view,poolno,root) result(rc)**


> ### Description
>  Exports all data from a dbase (or a pool of a database if poolno argument is provided), into a dbase_view object. If the underlying database is hierarchical, then the returned dbase_view provides a normalized view of the data.


> ### Example
> ```fortran
>  
>    rc = mydb%export(myview,poolno=3)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> view                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     | Data output from the dbase
> poolno               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Pool/partition id from which you want to take the data
> root                 |character(len=*)     |scalar               |                     |in                   |OPTIONAL             | Name of table below which you want to copy the data (for hierarchical databases)
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## dbase%select()
> **signature :         function generic_select(this,viewname,view,poolno,params_ll) result(rc)**


> ### Description
>  Runs an SQL query on the database, returning the results as a dbase_view object.


> ### Example
> ```fortran
>  
>    rc = mydb%select("robody.sql",myview)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> viewname             |character(len=*)     |scalar               |                     |in                   |                     | Name of the SQL query that you want to run
> view                 |class(abstract_dbase_view)|scalar               |                     |out                  |                     | Output data object containing the results from the query
> poolno               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Pool/parition id on which you want to run the query
> params_ll            |class(ll)            |scalar               |                     |in                   |OPTIONAL             | Linked list of key value pairs containing optional arguments specific to certain database types
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code supplied from lower level library


> **********************************************************************************


> ## dbase%put()
> **signature :         function generic_put(this,view,poolno) result(rc)**


> ### Description
>  Inserts data from the supplied dbase_view object into the database in the rows selected by the dbase_view%view_name SQL query. Following the select(),get(),put() access pattern used in ODB.


> ### Example
> ```fortran
>  
>    rc = mydb%select("robody.sql",myview)
>    call myview%fill_mdi()
>    rc = mydb%put(myview)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> view                 |class(abstract_dbase_view)|scalar               |                     |inout                |                     | Data to be inserted into the database (the view still remembers which SQL view it represents)
> poolno               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Pool/partition id into which you want to put the data
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code supplied from lower level library


> **********************************************************************************


> ## dbase%destroy()
> **signature :         subroutine generic_destroy(this)**


> ### Description
>  Destructor: frees up memory used by the dbase object.


> ### Example
> ```fortran
>  
>    call mydb%destroy()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## dbase%set_npools()
> **signature :     subroutine set_npools(this,npools)**


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase)         |scalar               |                     |inout                |                     |                     
> npools               |integer(kind=jpin)   |scalar               |                     |in                   |                     |                     


> **********************************************************************************
