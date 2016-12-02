!+ Module for reading netCDF file of geo_means, normalizing the fields it
!-------------------------------------------------------------------------------

PROGRAM sat_normalize_geo

!-------------------------------------------------------------------------------
!
! Description:
!    The program reads a netCDF containing accumulated but not yet
!    normalized fields on a geographical grid. The fields are
!    normalized using the information about the number of observations
!    in each grid square from the field 'number' (this MUST be present 
!    obviously). For RMS fields the sqrt is taken.
!    Normalized fields are written back to the same netCDF file and
!
! Warning : Assumption about netCDF file : missing data value stored as
!            attribute 'missing_value' with variable 'number'
!
! Author : Christina K"opken, stc@ecmwf.int
!
! History:
! Version    Date       Name			Change
! ---------- ---------- ----------------------- ----------------
! Initial               Christina K"opken
!            Jan. 2005  Gerald van der Grijn	Added extra dimension (flag) to netCDF
!=====================================================================================

  USE mod_netcdf

  IMPLICIT NONE

  CHARACTER (LEN=100)  :: file_nc, comment=" "

  INTEGER       :: &
    nlon     ,&!
    nlat     ,&!
    nselect  ,&!
    nflag    ,&!
    i,j,k,l  ,&!
    ierr

  REAL, DIMENSION(:,:,:,:), ALLOCATABLE    ::  &
    a_number    ,&!
    a_obs       ,&!
    a_fg_dep    ,&!
    a_an_dep    ,&!
    a_bcor      ,&!
    a_obs_stdv   ,&!
    a_fg_dep_stdv,&!
    a_an_dep_stdv,&!
    a_bcor_stdv    !

! variables for netCDF
!-----------------------
  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    start(4)    ,&! indices for start of each dimension of the 3D field arrays
    count(4)    ,&! size of each of the dimensionss of the 3D field arrays

    nvatts      ,&! # of attributes assoc to given var
    nvdims      ,&! # of variable dimensions
    dimsiz      ,&! array holding dimension sizes

    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length

    varid       ,&! variable handle
    vartyp      ,&! netCDF variable type

    varid_chan=-1      ,&! pointer to stored channel array
    varid_t=-1         ,&! pointer to times array
    varid_num=-1       ,&! pointer to obs
    varid_obs=-1       ,&! pointer to obs
    varid_fg_dep=-1    ,&! pointer to FG departures
    varid_an_dep=-1    ,&! pointer to analysis departures
    varid_bcor=-1      ,&! pointer to  bias cirrections
    varid_obs_stdv=-1   ,&! pointer to obs
    varid_fg_stdv=-1    ,&! pointer to FG departures
    varid_an_stdv=-1    ,&! pointer to analysis departures
    varid_bcor_stdv=-1  ,&! pointer to  bias cirrections

    varsize_t   ,&!
    varsize_lat,&!
    varsize_lon,&!
    varsize_nchan,&!
    varsize_flag
    
  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  REAL   :: &
    miss_nc     ! default value in netCDF file

  CHARACTER (LEN=31) :: &
    attnam    ,&! attribute name
    varnam    ,&! variable names
    dimnam      ! dimension names

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval      ! numerical data area

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival      ! numerical data area

  LOGICAL, ALLOCATABLE :: mask(:,:,:,:)
  REAL                 :: zmin, zmax, zsum

!-------------------------------------------------------------------------------

  READ(5,'(a)') file_nc

!-------------------------------------------------------------------------------
! Section 1: Open netCDF file and read global info
!-------------------------------------------------------------------------------

  PRINT*,'Normalize fields in file :',file_nc
  iret = nf_open(file_nc,nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 1a: Get number of dimensions, variables, and read global attributes.
!-------------------------------------------------------------------------------

  PRINT *
  PRINT *,'Read global attributes of netCDF file :'

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types 
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
      PRINT *,attnam,(text(k),k=1,attlen)
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
! Check that fields have not been normalized already !
      IF (attnam == 'date_end' .and. ival(1) /= 0 ) THEN
         PRINT *,'Fields are already normalized ?!?! date_end != 0 ',ival(1)
         STOP 'I STOP'
      ENDIF
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      PRINT *,attnam,(rval(k),k=1,attlen)
      deallocate(rval)
    ENDIF

  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Get variable names, set pointers to the fields
!            Check variable types and dimensions
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read variables names and check that fields have identical dimensions'

! set dimension sizes, used then for cheking that all fields have the
! same dimensions
  nlon =-1 ; varsize_lon =-1
  nlat =-1 ; varsize_lat =-1
  nselect=-1 ; varsize_nchan=-1
  nflag=-1 ; varsize_flag=-1


  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'date' ) THEN
      IF (nvdims /= 1 ) STOP 'Error in dimension of time array'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
    ELSEIF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' &
           .and. varnam /= 'flag' .and. varnam /= 'date' &
	   .and. varnam /= 'num_tot') THEN
      IF (nvdims /= 4 ) STOP 'Error in dimension of geo arrays (1)'
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon') varsize_lon=dimsiz
         IF (dimnam == 'lat') varsize_lat=dimsiz
         IF (dimnam == 'nchan') varsize_nchan=dimsiz
	 IF (dimnam == 'flag') varsize_flag=dimsiz
         IF (nlon  == -1) nlon =varsize_lon
         IF (nlat  == -1) nlat =varsize_lat
         IF (nselect== -1) nselect=varsize_nchan
	 IF (nflag== -1) nflag=varsize_flag
      ENDDO
! check that dimensions of the different fields are identical
      IF (varsize_lon /= nlon .or. varsize_lat /= nlat .or.  &
          varsize_nchan /= nselect .or. varsize_flag /= nflag) STOP 'Error in dimension of geo arrays (2)'
! assign pointers to fields
      IF(varnam == 'number' ) THEN
         varid_num=varid
! get missing data value
         iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
         PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF
      IF(varnam == 'obs' ) varid_obs=varid
      IF(varnam == 'fg_dep' ) varid_fg_dep=varid
      IF(varnam == 'an_dep' ) varid_an_dep=varid
      IF(varnam == 'bcor' ) varid_bcor=varid
      IF(varnam == 'obs_stdv' ) varid_obs_stdv=varid
      IF(varnam == 'fg_stdv' ) varid_fg_stdv=varid
      IF(varnam == 'an_stdv' ) varid_an_stdv=varid
      IF(varnam == 'bcor_stdv' ) varid_bcor_stdv=varid
      PRINT *,'Field found/pointer : ',varnam,varid
    ENDIF

  ENDDO varid_loop

  IF (varid_num == -1) THEN
     PRINT *,'Error : No field containing number of obs found ...'
     PRINT *,'        ....I can''t do a normalization without !!'
     STOP
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Read fields, normalize, and write back normalized fields
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read fields and normalize and write back'

  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=1
  count(1)=nflag
  count(2)=nselect
  count(3)=nlat
  count(4)=nlon

  ALLOCATE(a_number(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
  ALLOCATE(mask(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret

  iret=nf_get_var_real(ncid, varid_num, a_number)
  mask=.true.
  WHERE (a_number == miss_nc) mask=.false.
  zmin=MINVAL(a_number, MASK=mask)
  zmax=MAXVAL(a_number, MASK=mask)
  zsum=SUM(a_number, MASK=mask)
  PRINT *,'Write : number of obs : min,max,tot', zmin,zmax, zsum
  iret=nf_put_vara_real(ncid, varid_num, start, count, a_number)
  call check_err(iret)
  IF(varid_obs /= -1) THEN
     ALLOCATE(a_obs(nflag,nselect,nlat,nlon)         , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_obs, a_obs)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately.    
!    WHERE (a_number /= miss_nc) a_obs     = a_obs / a_number
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_obs(l,k,j,i) =  a_obs(l,k,j,i) / a_number(l,k,j,i)
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO
     zmin=MINVAL(a_obs, MASK=mask)
     zmax=MAXVAL(a_obs, MASK=mask)
     PRINT *,'Write : obs : min,max,sum',zmin,zmax,SUM(a_obs, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_obs, start, count, a_obs) 
     call check_err(iret)
  ENDIF

  IF(varid_obs_stdv /= -1) THEN
     ALLOCATE(a_obs_stdv(nflag,nselect,nlat,nlon)     , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_obs_stdv, a_obs_stdv)
     zmin=MINVAL(a_obs_stdv, MASK=mask)
     zmax=MAXVAL(a_obs_stdv, MASK=mask)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc)
!     a_obs_stdv    = a_obs_stdv/a_number - a_obs*a_obs
!     a_obs_stdv    = sqrt(MAX(0.0,a_obs_stdv))
!    END WHERE
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_obs_stdv(l,k,j,i) =  a_obs_stdv(l,k,j,i)/a_number(l,k,j,i) - a_obs(l,k,j,i)*a_obs(l,k,j,i)
	       a_obs_stdv(l,k,j,i) =  sqrt(MAX(0.0,a_obs_stdv(l,k,j,i)))
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO 
     zmin=MINVAL(a_obs_stdv, MASK=mask)
     zmax=MAXVAL(a_obs_stdv, MASK=mask)
     PRINT *,'Write : a_obs_stdv : min,max,sum',zmin,zmax,SUM(a_obs_stdv, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_obs_stdv, start, count, a_obs_stdv)
     call check_err(iret)
     DEALLOCATE(a_obs)
     DEALLOCATE(a_obs_stdv)
  ENDIF

  IF(varid_fg_dep /= -1) THEN
     ALLOCATE(a_fg_dep(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_fg_dep, a_fg_dep)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc) a_fg_dep     = a_fg_dep / a_number
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_fg_dep(l,k,j,i) =  a_fg_dep(l,k,j,i) / a_number(l,k,j,i)
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO
     zmin=MINVAL(a_fg_dep, MASK=mask)
     zmax=MAXVAL(a_fg_dep, MASK=mask)
     PRINT *,'Write : fg_dep : min,max,sum',zmin,zmax,SUM(a_fg_dep, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_fg_dep, start, count, a_fg_dep) 
     call check_err(iret)
  ENDIF

  IF(varid_fg_stdv /= -1) THEN
     ALLOCATE(a_fg_dep_stdv(nflag,nselect,nlat,nlon)  , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_fg_stdv, a_fg_dep_stdv)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc)
!      a_fg_dep_stdv = a_fg_dep_stdv/a_number - a_fg_dep*a_fg_dep
!      a_fg_dep_stdv = sqrt(MAX(0.0,a_fg_dep_stdv))
!    END WHERE
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_fg_dep_stdv(l,k,j,i) =  a_fg_dep_stdv(l,k,j,i)/a_number(l,k,j,i) - a_fg_dep(l,k,j,i)*a_fg_dep(l,k,j,i)
	       a_fg_dep_stdv(l,k,j,i) =  sqrt(MAX(0.0,a_fg_dep_stdv(l,k,j,i)))
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO 
     zmin=MINVAL(a_fg_dep_stdv, MASK=mask)
     zmax=MAXVAL(a_fg_dep_stdv, MASK=mask)
     PRINT *,'Write : a_fg_dep_stdv : min,max,sum',zmin,zmax,SUM(a_fg_dep_stdv, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_fg_stdv, start, count, a_fg_dep_stdv)
     call check_err(iret)
     DEALLOCATE(a_fg_dep)
     DEALLOCATE(a_fg_dep_stdv)
  ENDIF

  IF(varid_an_dep /= -1) THEN
     ALLOCATE(a_an_dep(nflag,nselect,nlat,nlon)      , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_an_dep, a_an_dep)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc) a_an_dep     = a_an_dep / a_number
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_an_dep(l,k,j,i) =  a_an_dep(l,k,j,i) / a_number(l,k,j,i)
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO
     zmin=MINVAL(a_an_dep, MASK=mask)
     zmax=MAXVAL(a_an_dep, MASK=mask)
     PRINT *,'Write : an_dep : min,max,sum',zmin,zmax,SUM(a_an_dep,MASK=mask)
     iret=nf_put_vara_real(ncid, varid_an_dep, start, count, a_an_dep) 
     call check_err(iret)
  ENDIF

  IF(varid_an_stdv /= -1) THEN
     ALLOCATE(a_an_dep_stdv(nflag,nselect,nlat,nlon)  , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_an_stdv, a_an_dep_stdv)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc) 
!      a_an_dep_stdv = a_an_dep_stdv/a_number - a_an_dep*a_an_dep
!      a_an_dep_stdv = sqrt(MAX(0.0,a_an_dep_stdv))
!    END WHERE
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_an_dep_stdv(l,k,j,i) =  a_an_dep_stdv(l,k,j,i)/a_number(l,k,j,i) - a_an_dep(l,k,j,i)*a_an_dep(l,k,j,i)
	       a_an_dep_stdv(l,k,j,i) =  sqrt(MAX(0.0,a_an_dep_stdv(l,k,j,i)))
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO 
     zmin=MINVAL(a_an_dep_stdv, MASK=mask)
     zmax=MAXVAL(a_an_dep_stdv, MASK=mask)
     PRINT *,'Write : a_an_dep_stdv : min,max,sum',zmin,zmax,SUM(a_an_dep_stdv, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_an_stdv, start, count, a_an_dep_stdv)
     call check_err(iret)
     DEALLOCATE(a_an_dep)
     DEALLOCATE(a_an_dep_stdv)
  ENDIF

  IF(varid_bcor /= -1) THEN
     ALLOCATE(a_bcor(nflag,nselect,nlat,nlon)        , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_bcor, a_bcor)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc) a_bcor       = a_bcor / a_number
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_bcor(l,k,j,i) =  a_bcor(l,k,j,i) / a_number(l,k,j,i)
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO
     zmin=MINVAL(a_bcor, MASK=mask)
     zmax=MAXVAL(a_bcor, MASK=mask)
     PRINT *,'Write : a_bcor : min,max,sum',zmin,zmax,SUM(a_bcor, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_bcor, start, count, a_bcor)
     call check_err(iret)
  ENDIF

  IF(varid_bcor_stdv /= -1) THEN
     ALLOCATE(a_bcor_stdv(nflag,nselect,nlat,nlon)    , STAT = iret )   ; ierr=ierr+iret
     iret=nf_get_var_real(ncid, varid_bcor_stdv, a_bcor_stdv)
! GvdG   Comment the where statement as it causes memory problems for AIRS (too large
! GvdG   arrays). Do nested loops instead to deal with array elements seperately. 
!    WHERE (a_number /= miss_nc)
!      a_bcor_stdv   = a_bcor_stdv/a_number - a_bcor*a_bcor
!      a_bcor_stdv   = sqrt(MAX(0.0,a_bcor_stdv))
!    END WHERE
     DO i=1,nlon
       DO j=1,nlat
         DO k=1,nselect
	   DO l=1,nflag
             IF(a_number(l,k,j,i) /= miss_nc) THEN
	       a_bcor_stdv(l,k,j,i) =  a_bcor_stdv(l,k,j,i)/a_number(l,k,j,i) - a_bcor(l,k,j,i)*a_bcor(l,k,j,i)
	       a_bcor_stdv(l,k,j,i) =  sqrt(MAX(0.0,a_bcor_stdv(l,k,j,i)))
	     ENDIF
           ENDDO
         ENDDO
       ENDDO
     ENDDO 
     zmin=MINVAL(a_bcor_stdv, MASK=mask)
     zmax=MAXVAL(a_bcor_stdv, MASK=mask)
     PRINT *,'Write : a_bcor_stdv : min,max,sum',zmin,zmax,SUM(a_bcor_stdv, MASK=mask)
     iret=nf_put_vara_real(ncid, varid_bcor_stdv, start, count, a_bcor_stdv)
     call check_err(iret)
     DEALLOCATE(a_bcor)
     DEALLOCATE(a_bcor_stdv)
  ENDIF

!-------------------------------------------------------------------------------
! Section 4: Update the global (header) attributes
!-------------------------------------------------------------------------------
! read time and get last time in average
  ALLOCATE(ival(varsize_t)      , STAT = iret )   ; ierr=ierr+iret
  iret=nf_get_var_int(ncid, varid_t, ival)
  PRINT *,'Write : Last time in average ', ival(varsize_t)

! update global header
  iret=NF_REDEF(ncid)
  call check_err(iret)
  comment(1:42)='Mean fields and STDV fields are normalized'
  iret=nf_put_att_text(ncid, NF_GLOBAL, 'comment1',LEN_TRIM(comment), comment)
  comment(1:42)=' '
  iret=nf_put_att_text(ncid, NF_GLOBAL, 'comment2',LEN_TRIM(comment), comment)
  call check_err(iret)

  iret=nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, ival(varsize_t))

  iret = nf_enddef(ncid)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 10: Close netCDF file
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Close netCDF file'
  iret = nf_close(ncid)
  call check_err(iret)

CONTAINS

! Subroutine for errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
  INTEGER iret
  INCLUDE 'netcdf.inc'
  IF (iret /= NF_NOERR) THEN
    print *, nf_strerror(iret)
    STOP
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE check_err

!-------------------------------------------------------------------------------
END PROGRAM sat_normalize_geo
