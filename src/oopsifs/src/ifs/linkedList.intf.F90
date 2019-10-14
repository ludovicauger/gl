!
! Copyright 2016 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!
!> Linked list interface block
!
!
!> Node of a linked list
type :: node_t
  integer                     :: key
  class(LISTED_TYPE), pointer :: element
  type(node_t), pointer  :: next => NULL()
end type

!> Registry type
type :: registry_t
  integer               :: count  = 0
  type(node_t), pointer :: head   => NULL()
 contains
  procedure :: add
  procedure :: insert
  procedure :: get
  procedure :: remove
  procedure :: finalize
end type

