

# column


## Description
 Encapsulates column meta-data (and optionally data as well)


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
name                 |character(len=strlen)|scalar               |                     | Column name e.g. "obsvalue@body"
data_type            |integer(kind=jpin)   |scalar               |                     | Column type (as defined by types in dbase_kinds_mod.F90)
table                |character(len=strlen)|scalar               |                     | Table with which this column is associated
bitfield_meta        |type(bitfield)       |scalar               |                     | Bitfield meta-data (if column is of Bitfield type)
data                 |type(column_data_container)|scalar               |                     | Data container (can be compressed or uncompressed). Not always used.



## Procedures
Name                 |Description          
---------------------|---------------------
compress             | Compress the data stored in the data container of this column object
decompress           | Decompress the data stored in the data container of this column object
serialize            | Serializes column object into a real array buffer
deserialize          | Deserializes data from real array buffer into this column object.
copy_meta_from       | Copy column metadata from other_col into this column
copy_column          |                     
final                | Destructor for column object


**********************************************************************************


## Type-bound procedure details:


> ## column%compress()
> **signature :     subroutine compress_column(this)**


> ### Description
>  Compress the data stored in the data container of this column object


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## column%decompress()
> **signature :     subroutine decompress_column(this)**


> ### Description
>  Decompress the data stored in the data container of this column object


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |inout                |                     |                     


> **********************************************************************************


> ## column%serialize()
> **signature :     function serialize_column(this) result(zbuf)**


> ### Description
>  Serializes column object into a real array buffer


> ### Example
> ```fortran
>  
>     z = mycol%serialize()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |in                   |                     |                     
> zbuf                 |real(kind=jprl)      |1d array             |Allocatable          |out                  |                     | Output buffer       


> **********************************************************************************


> ## column%deserialize()
> **signature :     subroutine deserialize_column(this,zbuf,only_header)**


> ### Description
>  Deserializes data from real array buffer into this column object.


> ### Example
> ```fortran
>  
>    z = oldcol%serialize()
>    call mycol%deserialize(z)
>       ! "mycol" is now a copy olf "oldcol"
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |inout                |                     |                     
> zbuf                 |real(kind=jprl)      |1d array             |Allocatable          |in                   |                     | Input buffer containing serialized data
> only_header          |logical              |scalar               |                     |in                   |OPTIONAL             |                     


> **********************************************************************************


> ## column%copy_meta_from()
> **signature :     subroutine copy_meta_from(this,other_col)**


> ### Description
>  Copy column metadata from other_col into this column


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |inout                |                     |                     
> other_col            |type(column)         |scalar               |                     |in                   |                     | Column object from which you want to copy the meta-data


> **********************************************************************************


> ## column%copy_column()
> **signature :     subroutine copy_column(copy_to_this,this)**


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> copy_to_this         |class(column)        |scalar               |                     |out                  |                     |                     
> this                 |class(column)        |scalar               |                     |in                   |                     |                     


> **********************************************************************************


> ## column%final()
> **signature :     subroutine final_column(this)**


> ### Description
>  Destructor for column object


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(column)        |scalar               |                     |inout                |                     |                     


> **********************************************************************************
