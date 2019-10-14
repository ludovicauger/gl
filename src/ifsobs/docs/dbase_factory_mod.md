

# dbase_factory


## Description
 Database factory: used to instantiate dbase class objects.


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------



## Procedures
Name                 |Description          
---------------------|---------------------
init                 | Initialize the dbase_factory. Tells it to produce objects of the type specified by the input string.
create_dbase         | Returns a pointer (class(dbase)) to a newly created database object of the type previously specified during %init().
final                | Destructor: frees up memory used by this dbase_factory.


**********************************************************************************


## Type-bound procedure details:


> ## dbase_factory%init()
> **signature :     subroutine init(this, string)**


> ### Description
>  Initialize the dbase_factory. Tells it to produce objects of the type specified by the input string.


> ### Example
> ```fortran
>  
>     call my_factory%init("odb1")
>        ! The next time my_factory%create_dbase is called, it will produce an odb1_dbase object.
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase_factory) |scalar               |                     |inout                |                     |                     
> string               |character(len=*)     |scalar               |                     |in                   |                     | String describing type of dbase that this factory produces ("odb1","odb2","netcdf" etc) 


> **********************************************************************************


> ## dbase_factory%create_dbase()
> **signature :     function create_dbase(this,nproc,procid)  result(ptr)**


> ### Description
>  Returns a pointer (class(dbase)) to a newly created database object of the type previously specified during %init().


> ### Example
> ```fortran
>  
>    class(dbase),pointer   :: mydbase
>    call my_factory%init("odb1")
>    mydbase => my_factory%create_dbase()
>     ! mydbase now points to an odb1_dbase object (stored within the factory)
> 
>   Note: if nproc or procid optional arguements are provided it creates a parallel/pooled database object.
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase_factory) |scalar               |                     |inout                |                     |                     
> nproc                |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Number of parallel processes
> procid               |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Id of this parallel process
> ptr                  |class(dbase)         |scalar               |                     |out                  |                     | Pointer to newly created dbase object


> **********************************************************************************


> ## dbase_factory%final()
> **signature :     subroutine final(this)**


> ### Description
>  Destructor: frees up memory used by this dbase_factory.


> ### Example
> ```fortran
>  
>     call my_factory%final()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(dbase_factory) |scalar               |                     |inout                |                     |                     


> **********************************************************************************
