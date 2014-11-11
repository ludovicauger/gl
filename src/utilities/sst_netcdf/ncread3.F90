      subroutine ncread3(ncid,vname,rvals,xlen,ylen,tlen,lverbose)
      use netcdf
      IMPLICIT NONE
      character(len=*), INTENT(IN)        :: vname
      integer, INTENT(IN) :: ncid,xlen,ylen,tlen
      logical, INTENT(IN) :: lverbose
      real*4, INTENT(OUT) :: rvals(xlen,ylen,tlen)
      integer*2,allocatable :: ivals(:,:,:)
      integer,allocatable :: jvals(:,:,:)
      real*8,allocatable :: dvals(:,:,:)
      real :: factor,offset
      integer :: xtypev,vid
      character(len=nf90_max_name)        :: varname
      INTEGER :: ICODR
!
      varname=vname(1:len_trim(vname))
      icodr=nf90_inq_varid(ncid,varname,vid)
      if (icodr/=nf90_noerr) then
        print *,' ncread3: erreur variable ',                   &
                vname(1:len_trim(vname)),'->',nf90_strerror(icodr) 
        stop        
      else
        icodr=nf90_inquire_variable(ncid,vid,xtype=xtypev)
        select case(xtypev)
          case(nf90_float)
            icodr=nf90_get_var(ncid,vid,rvals)
          case(nf90_short)
            allocate(ivals(xlen,ylen,tlen))      
            icodr=nf90_get_var(ncid,vid,ivals)
          case(nf90_double)
            allocate(dvals(xlen,ylen,tlen))      
            icodr=nf90_get_var(ncid,vid,dvals)
          case(nf90_int)
            allocate(jvals(xlen,ylen,tlen))      
            icodr=nf90_get_var(ncid,vid,jvals)
        end select        
        if (icodr/=nf90_noerr) then
          print *,' ncread3: erreur lecture variable ',                 &
                  vname(1:len_trim(vname)),'->',nf90_strerror(icodr) 
          stop        
        else
          if (lverbose) then
           print *,' ncread3:lecture variable ',vname(1:len_trim(vname))
          endif
          select case(xtypev)
            case(nf90_short)
                  rvals(:,:,:)=ivals(:,:,:)
                  deallocate(ivals)
            case(nf90_double)
                  rvals(:,:,:)=dvals(:,:,:)
                  deallocate(dvals)
            case(nf90_int)
                  rvals(:,:,:)=jvals(:,:,:)
                  deallocate(jvals)
          end select        
          icodr=nf90_inquire_attribute(ncid,vid,'scale_factor')
          if (icodr==nf90_noerr) then
                icodr=nf90_get_att(ncid,vid,'scale_factor',factor)
                if (icodr==nf90_noerr) then
                        rvals(:,:,:)=rvals(:,:,:)*factor
                else        
                  print *,' ncread3: erreur scale_factor variable ',    &
                  vname(1:len_trim(vname)),'->',nf90_strerror(icodr) 
                  stop
                endif
          endif
          icodr=nf90_inquire_attribute(ncid,vid,'add_offset')
          if (icodr==nf90_noerr) then
                icodr=nf90_get_att(ncid,vid,'add_offset',offset)
                if (icodr==nf90_noerr) then
                        rvals(:,:,:)=rvals(:,:,:)+offset
                else        
                  print *,' ncread3: erreur add_offset variable ',      &
                  vname(1:len_trim(vname)),'->',nf90_strerror(icodr) 
                  stop
                endif
          endif
        endif
      endif
      return
      endsubroutine ncread3
