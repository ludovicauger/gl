program main
    use hash_map_mod
    use ifsobs_abort_mod

    implicit none

    type(hash_map)       :: myhashmap
    integer              :: out
    integer              :: rc 

    write(0,*) 'Testing hashmap:'

    ! Initialize the hash map
    call myhashmap%init()
    write(0,*)  '   PASS: %init() completed without issues.'

    ! Put some values in
    rc = myhashmap%put("foo",1)
    rc = myhashmap%put("bar",2)
    rc = myhashmap%put("anna",3)
    rc = myhashmap%put("elsa",4)
    write(0,*)  '   PASS: %put() successfully used to store several values.'

    ! Retrieve some values
    out = myhashmap%get("bar")
      
    if(out /= 2)then
        write(0,*) 'FAIL: %get() output from hashmap was not as expected. Input : 2, Output : ',out
        call ifsobs_abort()
    endif

    out = myhashmap%get("elsa")
  
    if(out /= 4)then
        write(0,*) 'FAIL: %get() output from hashmap was not as expected. Input : 4, Output : ',out
        call ifsobs_abort()
    endif
    write(0,*) '   PASS: %get() succesfully used to retrieve values.'

    ! Check that if item is not found it returns INT_MDI
    out = myhashmap%get("notthere")
    if(out /= INT_MDI)then
        write(0,*) 'FAIL: %get() output not as expected when requesting item not in hashmap.'
        write(0,*) '      Expected : ',INT_MDI, ' but got : ',out
        call ifsobs_abort()
    endif
    write(0,*) '   PASS: %get() returned INT_MDI when requesting a key not stored in the hashmap.'

    call myhashmap%final()
    if(allocated(myhashmap%kvs))then
        write(0,*) 'FAIL: %final() something went wrong with destructor. kvs not deallocated.'
        call ifsobs_abort()
    endif
    write(0,*) '   PASS: %final() called successfully.'

    write(0,*) 'SUCCESS: Unit tests for hash map all completed OK.'

end program main
