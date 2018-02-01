program main

  use dbase_kinds_mod
  use bitfield_mod
  use ifsobs_abort_mod

  implicit none

  type(bit)        :: my_bit
  type(bit)        :: my_other_bit
  type(bitfield)   :: mybitfield
  type(bitfield)   :: myotherbitfield

  real(kind=jprl), allocatable :: zbuf(:)
  

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 1. Test "bit" type %serialize() and %deserialize()
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing bit type:'

  my_bit%bitname = "active"
  my_bit%nbits   = 2

  zbuf = my_bit%serialize()
  call my_other_bit%deserialize(zbuf)

  if(.not.(my_bit == my_other_bit))then
     write(0,*) "Test FAIL: bit % serialize() and %deserialize() didn't work as expected."
     write(0,*) "           Input to serialize():"
     write(0,*) "             %bitname  : ",trim(my_bit%bitname)
     write(0,*) "             %nbits    : ",my_bit%nbits
     write(0,*) "           Output from deserialize():"
     write(0,*) "             %bitname  : ",trim(my_other_bit%bitname)
     write(0,*) "             %nbits    : ",my_other_bit%nbits
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: bit % serialize() and deserialize() working as expected"

  deallocate(zbuf)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 2. Test "bitfield" type %serialize() and %deserialize()
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing bitfield type:'

  ! Create a sample bitfield
  allocate(mybitfield%members(3))
  mybitfield%name = "datum_status@body"
  mybitfield%members(1)%bitname = "active"
  mybitfield%members(1)%nbits   = 1
  mybitfield%members(2)%bitname = "passive"
  mybitfield%members(2)%nbits   = 2
  mybitfield%members(3)%bitname = "rejected"
  mybitfield%members(3)%nbits   = 3

  zbuf = mybitfield%serialize()
  call myotherbitfield%deserialize(zbuf)

  if(.not.(mybitfield == myotherbitfield))then
     write(0,*) "Test FAIL: bitfield % serialize() and %deserialize() didn't work as expected."
     write(0,*) "           Input name      : ",trim(mybitfield%name)
     write(0,*) "           Input nmembers  : ",size(mybitfield%members,dim=1)
     write(0,*) "           Output name     : ",trim(myotherbitfield%name)
     write(0,*) "           Output nmembers : ",size(myotherbitfield%members,dim=1)
     write(0,*) "           mybitfield == myotherbitfield : ",(mybitfield == myotherbitfield)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: bitfield % serialize() and deserialize() working as expected"

  deallocate(zbuf)
  

end program main
