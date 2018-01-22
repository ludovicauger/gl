

# ll


## Description
 A simple implementation of a singly-linked list of ll_node objects. This (ll) is the head node and doesn't actually contain any data. 


## Example
```fortran
  
 
   Head [ll]  
      -next    ->   node [ll_node]
                     -key
                     -value
                     -next             ->  node [ll_node]
                                            -key
                                            -value
                                            -next         -> node [ll_node]

 ```


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
next                 |type(ll_node)        |scalar               |                     | Pointer to the first ll_node in the list
n                    |integer(kind=jpin)   |scalar               |                     | Number of nodes currently in the list



## Procedures
Name                 |Description          
---------------------|---------------------
append               | Add a new node to the end of the list, populated with the given key and value.
find_integer         | Searches the list for a node with the given key; if found returns the value from that node.
find_real            | Searches the list for a node with the given key; if found returns the value from that node.
find_character       |                     
find_generic         | Searches the list for a node with the given key; if found returns the value from that node as a class(*).
has_key              | Determines if any nodes in the list have the supplied key/label. 
begin                | Returns a linked list iterator object (ll_it).
deep_copy            | Copy a linked list. Note: this procedure is used to overload the "=" assignment operator.
to_int_arr           | Return an allocatable integer array of values stored in the list. If the values stored in the list are not integer or real, then it aborts.
print                | Print a human-readable summary of the list. Note: All keys in the list are printed, but printing of values is currently only implemented for real and integer values. 
destroy              | Destructor: frees up memory used by the linked list (including all of its nodes).


**********************************************************************************


## Type-bound procedure details:


> ## ll%append()
> **signature :      subroutine append(this,key,value)**


> ### Description
>  Add a new node to the end of the list, populated with the given key and value.


> ### Example
> ```fortran
>  
>    call mylist%append("mylabel",myvalue)
> 
>     Note: the value is unlimited polymorphic so can be of any type (intrinsic or derived)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |inout                |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Node key/label string
> value                |class(*)             |scalar               |                     |in                   |                     | Node value (can be of any type)


> **********************************************************************************


> ## ll%find_integer()
> **signature :      subroutine find_integer(this,key,value)**


> ### Description
>  Searches the list for a node with the given key; if found returns the value from that node.


> ### Example
> ```fortran
>  
>  Note: the generic %find() procedure automatically calls find_integer() if the supplied value was an integer.
> 
>     call mylist%append("a",1)
>     call mylist%append("b",2)
> 
>     call mylist%find("b",my_int_val)
>      - my_int_val is now 2
>  
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Key/label of the node that you are searching for
> value                |integer(kind=jpin)   |scalar               |                     |out                  |                     | Value returned from the requested node (if found)


> **********************************************************************************


> ## ll%find_real()
> **signature :     subroutine find_real(this,key,value)**


> ### Description
>  Searches the list for a node with the given key; if found returns the value from that node.


> ### Example
> ```fortran
>  
>  Note: the generic %find() procedure automatically calls find_real() if the supplied value was a real.
> 
>     call mylist%append("a",1.0)
>     call mylist%append("b",2.0)
> 
>     call mylist%find("b",my_real_val)
>      ! my_int_val is now 2.0
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Key/label of the node that you are searching for
> value                |real(kind=jprl)      |scalar               |                     |out                  |                     | Value returned from the requested node (if found)


> **********************************************************************************


> ## find_character
> **signature : **


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------


> **********************************************************************************


> ## ll%find_generic()
> **signature :     subroutine find_generic(this,key,value)**


> ### Description
>  Searches the list for a node with the given key; if found returns the value from that node as a class(*).


> ### Example
> ```fortran
>  
>  Note: this version returns a pointer to an unlimited polymorphic (class(*)) object. 
> 
>     type(my_type)                 :: obj1
>     type(my_other_type)           :: obj2    
>     class(*), pointer             :: my_poly
> 
>     call mylist%append("a",obj1)
>     call mylist%append("b",obj2)
> 
>     call mylist%find_generic("b",my_poly)
>      ! my_poly is now a pointer to a "my_other_type" object
>      ! But because this is class(*) we can only use it within a "select type" clause
>     
>     select type(my_poly)
>        type is (my_other_type)
>          ! Do something useful with my_poly
>     end select
>  
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     | Key/label of the node that you are searching for
> value                |class(*)             |scalar               |                     |out                  |                     | Pointer to the value in the requested node


> **********************************************************************************


> ## ll%has_key()
> **signature :     function has_key(this,key) result(exists)**


> ### Description
>  Determines if any nodes in the list have the supplied key/label. 


> ### Example
> ```fortran
>  
>    key_exists = mylist%has_key("mykey")
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> key                  |character(len=*)     |scalar               |                     |in                   |                     |                     
> exists               |logical              |scalar               |                     |out                  |                     | True if any nodes in the list have the supplied key


> **********************************************************************************


> ## ll%begin()
> **signature :      function begin(this) result(it)**


> ### Description
>  Returns a linked list iterator object (ll_it).


> ### Example
> ```fortran
>  
>        call mylist%append("label1",3)
>        call mylist%append("label2",3.14)
>        myit = mylist%begin()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> it                   |type(ll_it)          |scalar               |                     |out                  |                     | List iterator starting from the first node in the list


> **********************************************************************************


> ## ll%deep_copy()
> **signature :     subroutine deep_copy(copy_to_this,source_list)**


> ### Description
>  Copy a linked list. Note: this procedure is used to overload the "=" assignment operator.


> ### Example
> ```fortran
>  
>       call list_b%deep_copy(list_a)
> 
>    or achieve the same thing via the overloaded assignment operator:
>       b_list = a_list
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> copy_to_this         |class(ll)            |scalar               |                     |out                  |                     | This list (the one you are copying to)
> source_list          |type(ll)             |scalar               |                     |in                   |                     | List you are copying from


> **********************************************************************************


> ## ll%to_int_arr()
> **signature :     subroutine to_int_arr(this,intarr)**


> ### Description
>  Return an allocatable integer array of values stored in the list. If the values stored in the list are not integer or real, then it aborts.


> ### Example
> ```fortran
>  
>     call mylist%to_int_arr(myarr)
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     
> intarr               |integer(kind=jpin)   |1d array             |Allocatable          |out                  |                     |                     


> **********************************************************************************


> ## ll%print()
> **signature :     subroutine print(this)**


> ### Description
>  Print a human-readable summary of the list. Note: All keys in the list are printed, but printing of values is currently only implemented for real and integer values. 


> ### Example
> ```fortran
>  
>   call mylist%print()
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |in                   |                     |                     


> **********************************************************************************


> ## ll%destroy()
> **signature :     recursive subroutine destroy_ll(this)**


> ### Description
>  Destructor: frees up memory used by the linked list (including all of its nodes).


> ### Example
> ```fortran
>  
>    call mylist%destroy()
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll)            |scalar               |                     |inout                |                     |                     


> **********************************************************************************


# ll_node


## Description
 Linked list node.


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------
key                  |character(len=strlen)|scalar               |                     | Node label (character string)
value                |class(*)             |scalar               |allocatable          | Contents of the node (can be of any type thanks to unlimited polymorphism)
next                 |type(ll_node)        |scalar               |                     | Pointer to next node in the list



## Procedures
Name                 |Description          
---------------------|---------------------
get_integer          | Return a copy of the value in this node.
get_real             | Return a copy of the value in this node.
get_character        |                     
get_generic          | Return a pointer to the value in this node.


**********************************************************************************


## Type-bound procedure details:


> ## ll_node%get_integer()
> **signature :     subroutine get_integer(this,value)**


> ### Description
>  Return a copy of the value in this node.


> ### Example
> ```fortran
>  
>    Note: get_integer() is accessed through the generic interface %get() if the supplied value was integer.
> 
>    call mynode%get(out_int_value)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll_node)       |scalar               |                     |in                   |                     |                     
> value                |integer(kind=jpin)   |scalar               |                     |inout                |                     | Copy of value from the node


> **********************************************************************************


> ## ll_node%get_real()
> **signature :     subroutine get_real(this,value)**


> ### Description
>  Return a copy of the value in this node.


> ### Example
> ```fortran
>  
>    Note: get_real() is accessed through the generic interface %get() if the supplied value was real.
> 
>    call mynode%get(out_real_value)
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll_node)       |scalar               |                     |in                   |                     |                     
> value                |real(kind=jprl)      |scalar               |                     |inout                |                     | Copy of value from the node


> **********************************************************************************


> ## get_character
> **signature : **


> ### Description
> 


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------


> **********************************************************************************


> ## ll_node%get_generic()
> **signature :     subroutine get_generic(this,value)**


> ### Description
>  Return a pointer to the value in this node.


> ### Example
> ```fortran
>  
>    Note: get_generic returns a pointer to the polymorphic (class(*)) value in the node.
> 
>    class(*), pointer      :: poly_value
>    call mynode%get(poly_value)
> 
>    select type(poly_value)
>       type is (expected_type)
>         ! do something useful with poly_value
>    end select
> 
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll_node)       |scalar               |                     |in                   |                     |                     
> value                |class(*)             |scalar               |                     |out                  |                     | Pointer to the node value (unlimited polymorphic)


> **********************************************************************************


# ll_it


## Description
 Linked list iterator.


## Members
Name                 |Type                 |Dimension            |Allocatable          |Description          
---------------------|---------------------|---------------------|---------------------|---------------------



## Procedures
Name                 |Description          
---------------------|---------------------
next                 | Advances the iterator to the next node in the list and returns a pointer to the ll_node object.
has_next             | Checks if there are any more list nodes over which to iterate.


**********************************************************************************


## Type-bound procedure details:


> ## ll_it%next()
> **signature :      function next(this) result(next_ll_node)**


> ### Description
>  Advances the iterator to the next node in the list and returns a pointer to the ll_node object.


> ### Example
> ```fortran
>  
>    myit = mylist%begin()
>    do while (myit%has_next())
>      node => myit%next()
>    enddo
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll_it)         |scalar               |                     |inout                |                     |                     
> next_ll_node         |type(ll_node)        |scalar               |                     |out                  |                     | Pointer to the next list node object


> **********************************************************************************


> ## ll_it%has_next()
> **signature :      function has_next(this)**


> ### Description
>  Checks if there are any more list nodes over which to iterate.


> ### Example
> ```fortran
>  
>    myit = mylist%begin()
>    do while(myit%has_next())
>       next_node => myit%next()
>    enddo
> ```


> ### Arguments
> Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
> ---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
> this                 |class(ll_it)         |scalar               |                     |inout                |                     |                     
> has_next             |logical              |scalar               |                     |out                  |                     | Returns False if the iterator has reached the last node in the list


> **********************************************************************************
