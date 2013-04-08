! --------------------------------------------------------------------
! Hans Hersbach ECMWF, October 2012; replace NULL column values by model info
!
! This module handles the interpolation of model fields 
! and the communication with odb files
!
module merge_model_info

# ifdef ODB_API_SUPPORT

    use binterpol
    use datstat
    use odb2
    implicit none

    private
    public merge_model, ini_merge_model, end_merge_model,&
         & find_merge_model_index, merge_model_stats

    character*240, pointer :: cfld(:) => NULL() ! associated column name
    integer      , pointer :: ifld(:) => NULL() ! associated column index
    real*8       , pointer :: xmis(:) => NULL() ! associated undefined value
    real         , pointer :: xint(:) => NULL() ! interpolated model values

    real                   :: xundef
    integer                :: nfld              ! number of model fields
    integer                :: ilat,ilon         ! lat/lon column idices

    type (dstat) , pointer :: stat(:) => NULL() ! statistics
    integer, parameter     :: nstat=4           ! 1: missing, 2-4: non missing
    character*30           :: stext(nstat)

    data stext / "ODB missing, model value: ", &
               & "Non-Missing, model value: ", &
               & "Non-Missing, ODB   value: ", &
               & "Non-Missing, ODB - model: "/

  contains
! --------------------------------------------------------------------

  subroutine ini_merge_model(fname,col,kfld)
! Call this only once

    integer         ,intent(in) ::       kfld
    character(len=*),intent(in) :: fname(kfld),col(kfld)

    integer :: i
    real    :: umis(kfld)
    
    nfld=kfld ; if(kfld<=0) return

    call end_merge_model ! clean up any previous allocations

    allocate(cfld(nfld),ifld(nfld),xmis(nfld),xint(nfld),stat(nfld))

    write(6,*)
    write(6,'(a)')"-Ini_merge_model: Create the following links:"
    write(6,'(x,a," <-- ",a)')"ODB-column", "Model Gribfile"
    do i=1,nfld
       cfld(i)=trim(col(i))
       write(*,'(x,a," <-- ",a)')trim(cfld(i)),trim(fname(i))
    enddo 
    write(6,*)

    xundef=rundef ; umis(:)=xundef
    call ini_interpol(fname,umis,nfld)

  end subroutine ini_merge_model

! --------------------------------------------------------------------

  subroutine end_merge_model
! Release memory
     integer :: i

     call end_interpol

     if (associated(cfld)) deallocate(cfld)
     if (associated(ifld)) deallocate(ifld)
     if (associated(xmis)) deallocate(xmis)
     if (associated(xint)) deallocate(xint)

     if (associated(stat )) then
        do i=1,nfld
           call dealloc_dstat(stat(i))
        enddo
        deallocate(stat)
     endif
  end subroutine end_merge_model

! --------------------------------------------------------------------

  subroutine find_merge_model_index(o2)
! Set up pointers to model fields and missing value indicators
! Call this routine once for each odb file

    type (todb2), intent(in) :: o2

    integer :: i

    if (nfld<=0) return ! Nothing to collocate with

    ilat=find_column(o2,"lat@hdr") ; if(ilat==0) call abort()
    ilon=find_column(o2,"lon@hdr") ; if(ilon==0) call abort()

    do i=1, nfld
       ifld(i)=find_column(o2, trim(cfld(i)) )
       if(ifld(i)==0) cycle   ! For this model field no column is found

       select case( o2%itype(ifld(i)) )
          case (ODB_INTEGER ) ; xmis(i)=iundef
          case (ODB_REAL    ) ; xmis(i)=rundef
       !  case (ODB_STRING  ) ; xmis(i)=cundef ! cannot interpolate strings 
       !  case (ODB_BITFIELD) ; xmis(i)=iundef ! cannot interpolate bitfields
          case default        ; call abort()
       end select

       call alloc_dstat(stat(i),nstat)
    enddo

  end subroutine find_merge_model_index

! --------------------------------------------------------------------
!
  subroutine merge_model(xcol,ncol)
! Does the actual job; xcol is both input and output

    real*8  , intent(inout) :: xcol(ncol)
    integer , intent(in   ) :: ncol

    integer             :: i,j
    real                :: xlat,xlon,xodb
    type(dstat),pointer :: ds

    if (nfld<=0) return  ! Nothing to interpolate 

    xlat=xcol(ilat) 
    xlon=xcol(ilon)
    call interpol(xint,xlat,xlon,nfld)

    do i=1,nfld
       j=ifld(i) 
       if ( j==0               ) cycle        ! column is not in this odb
       if ( xint(i) == rundef  ) cycle        ! no model info

       ds => stat(i)
       if ( xcol(j) == xmis(i) ) then         ! odb value is missing
          xcol(j)=xint(i)                     ! overwrite with model value
          call update_stat(ds,     xint(i),1)
       else
          xodb=xcol(j)
          call update_stat(ds,     xint(i),2)
          call update_stat(ds,xodb        ,3)
          call update_stat(ds,xodb-xint(i),4)
       endif
    enddo

  end subroutine merge_model

! --------------------------------------------------------------------

  subroutine merge_model_stats

    integer             :: i,j
    type(dstat),pointer :: ds

    do i=1,nfld 
       if (ifld(i)==0) cycle

       write(6,*)
       write(6,'(2a)')"-Merge_model_stats Column Statistics for: ",trim(cfld(i))
       write(6,'(x,a30,a10,3a12)')"","Number","Mean","STDV"

       ds => stat(i)
       do j=1,nstat
          if (ds%nd(j)==0) cycle
          write(6,'(x,a30,i10,3e12.3)')stext(j),ds%nd(j),ds%xm(j),ds%xs(j)
       enddo
    enddo
    write(6,*)

  end subroutine merge_model_stats

! --------------------------------------------------------------------

#endif

end module merge_model_info
