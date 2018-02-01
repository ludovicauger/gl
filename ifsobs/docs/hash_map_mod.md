

# hash_map


## Description
 Simple hash map implementation. Stores values hashed by supplied key.


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
hash_size            |integer(kind=jpin)   |scalar               |                     | Size of hash (must be less than MAX_HASH_SIZE parameter)
max_consec_collisions|integer(kind=jpin)   |scalar               |                     | Default number of maximum hash collisions that are allowed
kvs                  |type(kv)             |1d array             |allocatable          | Array of key/value objects
set                  |logical(kind=1)      |scalar               |                     | Array of logicals; True if a hash_map entry has already been filled (an optimization to avoid costly initialization)



## Procedures
Name                 |Description          
---------------------|---------------------
init                 | Initialize a hash_map object.
get                  | Get value associated with supplied key from hash_map.
put                  | Put value into the hash_map using supplied key.
final                | Destructor: frees up memory used by hash_map


**********************************************************************************


## Type-bound procedure details:


> ## hash_map%init()
> **signature :     subroutine init(this, hash_size, max_consec_collisions)**


> ### Description
>  Initialize a hash_map object.


> ### Example
> ```fortran
>  
>   call my_hm%init()
>    or
>   call my_hm%init(hash_size=18000)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(hash_map)      |scalar               |                     |inout                |                     |                     
> hash_size            |integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Size of hash_map (if supplied, overrides default value)
> max_consec_collisions|integer(kind=jpin)   |scalar               |                     |in                   |OPTIONAL             | Maximum number of consective collisions allowed (if supplied, overrides default)


> **********************************************************************************


> ## hash_map%get()
> **signature :     function get(this,key) result(value)**


> ### Description
>  Get value associated with supplied key from hash_map.


> ### Example
> ```fortran
>  
>    call my_hm%init()
>    rc = my_hm%put("a",1)
>    my_int_val = my_hm%get("a")
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(hash_map)      |scalar               |                     |in                   |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Key for which you want to extract value
> value                |integer(kind=jpin)   |scalar               |                     |out                  |                     | Output value copied from hash_map


> **********************************************************************************


> ## hash_map%put()
> **signature :     function put(this,key, value) result(rc)**


> ### Description
>  Put value into the hash_map using supplied key.


> ### Example
> ```fortran
>  
>    call my_hm%init()
>    rc = my_hm%put("a",1)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(hash_map)      |scalar               |                     |inout                |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Key used for hashing
> value                |integer(kind=jpin)   |scalar               |                     |in                   |                     | Value to be put into the hash_map
> rc                   |integer(kind=jpin)   |scalar               |                     |out                  |                     | Return code         


> **********************************************************************************


> ## hash_map%final()
> **signature :     subroutine final(this)**


> ### Description
>  Destructor: frees up memory used by hash_map


> ### Example
> ```fortran
>  
>      call my_hm%final()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(hash_map)      |scalar               |                     |                     |                     |                     


> **********************************************************************************
