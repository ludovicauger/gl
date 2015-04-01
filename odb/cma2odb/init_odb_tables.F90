SUBROUTINE init_odb_tables()
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : LCLDSINK, LMONITOR_OBSTATFC
USE YOMCOCTP , ONLY : NSSMI, NGTHRB, NGBRAD, NDWLPCD, NLIDAR, NRAINGG
USE YOEPHY   , ONLY : YREPHY
USE YOMVAR   , ONLY : LAEOLUSAMD
USE YOMDIMV  , ONLY : YRDIMV
USE yomdb
USE odb_module
implicit none
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "append_num.h"

INTEGER(KIND=JPIM)              :: ihandle, nmypools, jpool, ipoolno, j, jup
INTEGER(KIND=JPIM)              :: iret, iversion
INTEGER(KIND=JPIM)              :: info(4)
REAL(KIND=JPRB)                 :: zinfo(0)
INTEGER(KIND=JPIM), allocatable :: mypools(:)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
character(len=1)                :: CLAUX
character(len=20)               :: CLENV
INTEGER(KIND=JPIM)              :: isize, ioffset, ilen, rc, irows, icols, irad, iaeolus_hdr, ihdr, ibody, imxupd, idesc
LOGICAL                         :: LLauxiliary_present, LLtable_present, LLGBRAD, LLSSMI, LLNGTHRB, LLRAINGG
character(len=64)               :: CLtblname
INTEGER(KIND=JPIM)              :: nmxfcdiag, ifcdiag
REAL(kind=JPRB), ALLOCATABLE    :: body_links(:,:)
character(len=64)               :: colname(2)
integer(kind=JPIM)              :: colidx(2), idx_len_body, idx_offset_body
integer                         :: nlev


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAINGG=>YREPHY%LERAINGG)

call util_cgetenv('ODB_AUXILIARY_TABLES',' ',CLAUX,ilen)
LLauxiliary_present = (CLAUX == '1')

ihandle = getactivedb()

!== Pool information

nmypools = ODB_poolinfo(ihandle)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(ihandle, mypools)

do jpool=1,nmypools  ! each MPI processor owns several pools in the merged ECMA (one per observation group)
   ipoolno = mypools(jpool)


! For Aeolus
  if (.not.LAEOLUSAMD) then
! Only need the aeolus_l2c table to be added

! We update aeolus_hdr links
    iret = 0
    iversion=3
    CALL GETDB('INIT_TABLES', iversion, iaeolus_hdr, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    if (iaeolus_hdr>0) then
! We assume we have aeolus_hdr and we just update the links
      ioffset=0
      do j=1, iaeolus_hdr
        ROBHDR(j, MLNK_AEOLUS_HDR2AEOLUS_L2C(1)) = ioffset ! offset
        ROBHDR(j, MLNK_AEOLUS_HDR2AEOLUS_L2C(2)) =  1 ! length
        ioffset = ioffset +  1 
      enddo
      CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)
     
! we create aeolus_l2c table (aeolus_hdr-like table)
      rc = ODB_getsize(ihandle, '@aeolus_l2c', irows, icols, poolno=ipoolno)
      if (irows <= 0) then
        rc = ODB_remove(ihandle, '@aeolus_l2c', poolno=ipoolno)
        INFO(1) = iaeolus_hdr
        INFO(2) = ipoolno
        CALL GETATDB('@AEOLUS_L2C', -1, INFO, 2)
        CALL PUTATDB('@AEOLUS_L2C', -1,INFO,2)
      endif
    endif
  else
! Only need the aeolus_auxmet table to be added
    iret = 0
    iversion=3
    CALL GETDB('INIT_TABLES', iversion, iaeolus_hdr, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    if (iaeolus_hdr>0) then
! We assume we have aeolus_hdr and we just update the links
      ioffset=0
      do j=1, iaeolus_hdr
        ROBHDR(j, MLNK_AEOLUS_HDR2AEOLUS_AUXMET(1)) = ioffset ! offset
        ROBHDR(j, MLNK_AEOLUS_HDR2AEOLUS_AUXMET(2)) = NFLEVG + 1 ! length
        ioffset = ioffset + NFLEVG + 1 ! + 1 for the surface
      enddo
      CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

! We create aeolus_auxmet table to be filled later
      rc = ODB_getsize(ihandle, '@aeolus_auxmet', irows, icols, poolno=ipoolno)
      if (irows <= 0) then
        rc = ODB_remove(ihandle, '@aeolus_auxmet', poolno=ipoolno)
        INFO(1) = (NFLEVG + 1)*iaeolus_hdr
        INFO(2) = ipoolno
        CALL GETATDB('@AEOLUS_AUXMET', -1, INFO, 2)
! Fill in the lev@aeolus_auxmet value
        nlev=1
        do j=1, (NFLEVG + 1)*iaeolus_hdr
          if (nlev > (NFLEVG + 1)) nlev=1
          !if surface level
          if (nlev == (NFLEVG + 1)) then 
            SATHDR(j,MDB_LEV_AT_AEOLUS_AUXMET) = 0
          else
            SATHDR(j,MDB_LEV_AT_AEOLUS_AUXMET) = nlev
          endif
          nlev=nlev+1
        enddo
        CALL PUTATDB('@AEOLUS_AUXMET', -1, INFO, 2)
        rc = ODB_pack(ihandle, '@aeolus_auxmet', poolno=ipoolno)
      endif
    endif
  endif
  

! For codetype=NGTHRB (210)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NGTHRB, -1)

  LLNGTHRB = (iret > 0)

  do j=1, iret
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

    if (LCLDSINK) THEN
      ROBHDR(j, MLNK_RADIANCE2CLOUD_SINK(1)) = ROBSU(j, MLNK_HDR2SAT(1)) ! offset
      ROBHDR(j, MLNK_RADIANCE2CLOUD_SINK(2)) = ROBSU(j, MLNK_HDR2SAT(2)) ! length
    endif
  enddo
  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

! For codetype=NSSMI (215)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NSSMI, -1)

  LLSSMI = (iret > 0)

  do j=1, iret
    ROBHDR(j, MLNK_RADIANCE2ALLSKY(1)) = ROBSU(j, MLNK_HDR2SAT(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2ALLSKY(2)) = ROBSU(j, MLNK_HDR2SAT(2)) ! length

    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

  enddo

  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

!--- Body part i.e. version 2

! we first need to create the header-like tables (cloud_sink, allsky)

  rc = ODB_getsize(ihandle, '@radiance', irad, icols, poolno=ipoolno)
  rc = ODB_getsize(ihandle, '@cloud_sink', isize, icols, poolno=ipoolno)

  if (LCLDSINK .and. LLNGTHRB .and. isize <=0 ) then
    rc = ODB_remove(ihandle, '@cloud_sink', poolno=ipoolno)
    INFO(1) = irad
    INFO(2) = ipoolno
    CALL GETATDB('@CLOUD_SINK', -1, INFO, 2)
    CALL PUTATDB('@CLOUD_SINK', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@cloud_sink', poolno=ipoolno)
  endif
 

  rc = ODB_getsize(ihandle, '@allsky', isize, icols, poolno=ipoolno)


  if (LLSSMI .and. isize <=0 ) then
    rc = ODB_remove(ihandle, '@allsky', poolno=ipoolno)
    INFO(1) = irad
    INFO(2) = ipoolno
    CALL GETATDB('@ALLSKY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@allsky', poolno=ipoolno)
  endif


! For codetype=NSSMI (215)
  iret = 0
  iversion = 2
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NSSMI, -1)

  do j=1, iret

    ROBODY(j, MLNK_ALLSKY2ALLSKY_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBODY(j, MLNK_ALLSKY2ALLSKY_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

  enddo

  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

!-- Create body-like tables i.e. allsky_body

  rc = ODB_getsize(ihandle, '@body', ibody, icols, poolno=ipoolno)
  rc = ODB_getsize(ihandle, '@allsky_body', isize, icols, poolno=ipoolno)

  if (LLSSMI .and. isize <=0 ) then
    rc = ODB_remove(ihandle, '@allsky_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@ALLSKY_BODY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@allsky_body', poolno=ipoolno)
  endif

  if (LLSSMI .or. LLNGTHRB) then
    rc = ODB_getsize(ihandle, '@radiance_body', irows, icols, poolno=ipoolno)
    LLtable_present = (irows > 0)
    if (.not. LLtable_present) then
      rc = ODB_remove(ihandle, '@radiance_body', poolno=ipoolno)
      INFO(1) = ibody
      INFO(2) = ipoolno
      CALL GETATDB('@RADIANCE_BODY', -1, INFO, 2)
      CALL PUTATDB('@RADIANCE_BODY', -1, INFO, 2)
      rc = ODB_pack(ihandle, '@radiance_body', poolno=ipoolno)
    endif 
  endif

!-- Create modsurf tables
 iret = 0
 iversion = 1
 CALL GETDB('INIT_MODSURF', iversion, iret, info, 0, ZINFO, 0, &
         & -1, -1, ipoolno, -1, -1, -1)
 irows = iret
 ioffset=0
 do j=1, iret
   ROBSU(j, MLNK_HDR2MODSURF(1)) = ioffset ! offset
   ROBSU(j, MLNK_HDR2MODSURF(2)) = 1 ! length
   ioffset = ioffset + 1
 enddo
 CALL PUTDB('INIT_MODSURF', iversion, iret, info, 0, ZINFO, 0)

 rc = ODB_remove(ihandle, '@modsurf', poolno=ipoolno)
 INFO(1) = irows
 INFO(2) = ipoolno
 CALL GETATDB('@MODSURF', -1, INFO, 2)
 CALL PUTATDB('@MODSURF', -1, INFO, 2)
 rc = ODB_pack(ihandle, '@modsurf', poolno=ipoolno)


! For obstype=NGBRAD (14)
  iret = 0
  iversion = 1
  rc = ODB_getsize(ihandle, '@gbrad', isize, icols, poolno=ipoolno)
  CALL GETDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
  LLGBRAD = (iret > 0)
  if (LLGBRAD) THEN
    irows = iret
    ioffset=0
    do j=1, iret
      ROBSU(j, MLNK_HDR2GBRAD(1)) = ioffset ! offset
      ROBSU(j, MLNK_HDR2GBRAD(2)) = 1 ! length
      ioffset = ioffset + 1
    enddo
    CALL PUTDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0)

    if (isize <=0) then

      rc = ODB_remove(ihandle, '@gbrad', poolno=ipoolno)
      INFO(1) = irows
      INFO(2) = ipoolno
      CALL GETATDB('@GBRAD', -1, INFO, 2)
      CALL PUTATDB('@GBRAD', -1, INFO, 2)
      rc = ODB_pack(ihandle, '@gbrad', poolno=ipoolno)
    endif

! gbrad body part
    iret = 0
    iversion = 2
    CALL GETDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    do j=1, iret
      ROBSU(j, MLNK_GBRAD2GBRAD_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_GBRAD2GBRAD_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2))
    enddo
    CALL PUTDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@gbrad_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@GBRAD_BODY', -1, INFO, 2)
    CALL PUTATDB('@GBRAD_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@gbrad_body', poolno=ipoolno)
  end if


! For obstype=NRAINGG (17)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_RAINGG', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
  LLRAINGG = (iret > 0)
!*AF  if (LLRAINGG .and. LERAINGG) THEN
  if (LLRAINGG) THEN
    irows = iret
    ioffset=0
    do j=1, iret
      ROBSU(j, MLNK_HDR2RAINGG(1)) = ioffset ! offset
      ROBSU(j, MLNK_HDR2RAINGG(2)) = 1 ! length
      ioffset = ioffset + 1
    enddo
    CALL PUTDB('INIT_RAINGG', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@raingg', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@RAINGG', -1, INFO, 2)
    CALL PUTATDB('@RAINGG', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@raingg', poolno=ipoolno)

! raingg body part
    iret = 0
    iversion = 2
    CALL GETDB('INIT_RAINGG', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    do j=1, iret
      ROBSU(j, MLNK_RAINGG2RAINGG_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_RAINGG2RAINGG_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2))
    enddo
    CALL PUTDB('INIT_RAINGG', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@raingg_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@RAINGG_BODY', -1, INFO, 2)
    CALL PUTATDB('@RAINGG_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@raingg_body', poolno=ipoolno)
  end if


!-- Create auxiliary tables if necessary

  IF (LLauxiliary_present) THEN
    iret = 0
    iversion = 1
    CALL GETDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    irows = iret
    ioffset=0
    do j=1, iret
      ROBSU(j, MLNK_HDR2AUXILIARY(1)) = ioffset ! offset
      ROBSU(j, MLNK_HDR2AUXILIARY(2)) = 1 ! length
      ioffset = ioffset + 1
    enddo
    CALL PUTDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0)
    
    rc = ODB_remove(ihandle, '@auxiliary', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@AUXILIARY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@auxiliary', poolno=ipoolno)

! Body part
    iret = 0
    iversion = 2
    CALL GETDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    do j=1, iret
      ROBSU(j, MLNK_AUXILIARY2AUXILIARY_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_AUXILIARY2AUXILIARY_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2))
    enddo
    CALL PUTDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@auxiliary_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@AUXILIARY_BODY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@auxiliary_body', poolno=ipoolno)
  ENDIF

!-- Create update tables

  imxupd = ODB_getval(ihandle, '$nmxupd') ! This is the *TRUE* '$NMXUPD' as defined in data layout
  do jup=1, imxupd ! hardcoded value of max. number of updates
    iret = 0
    iversion = jup
    CALL GETDB('INIT_UPDATE', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    irows = iret
    do j=1, iret
      ROBSU(j, MLNK_HDR2UPDATE(1, jup)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_HDR2UPDATE(2, jup)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length
    enddo
    CALL PUTDB('INIT_UPDATE', iversion, iret, info, 0, ZINFO, 0)
    
    CALL append_num(CLtblname, '@update_', jup)
    rc = ODB_remove(ihandle, CLtblname, poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@UPDATE', jup, INFO, 2)
    CALL PUTATDB('@UPDATE', jup, INFO, 2)
    rc = ODB_pack(ihandle, CLtblname, poolno=ipoolno)
  enddo

  if (LMONITOR_OBSTATFC) then
! Create fcdiagnostic and fcdiagnostic_body tables.
! It is possible here because we have created desc tables when creating input databases
    nmxfcdiag = ODB_getval(ihandle, '$nmxfcdiag')
    CALL get_environment_variable('NFCDIAG', clenv)
    if (clenv /= ' ') then
      read(clenv,*) ifcdiag
    else
      ifcdiag = 0  
    endif
    if (ifcdiag > nmxfcdiag) then
      write(0,*) 'Error! You have more NFCDIAG than the maximum defined in cma.h', ifcdiag, nmxfcdiag
      call ODB_abort('CREATE_FCDIAG','update $nmxfcdiag in cma.h; parcma.F90, etc.')
    end if
    if (ifcdiag > 0) then

! Update links for fcdiagnostic table in desc table
      ! Get the number of rows in hdr table for this pool
      rc = ODB_getsize(ihandle,'@hdr',ihdr,icols,poolno=ipoolno)

      if (ihdr > 0) then
        rc = ODB_getsize(ihandle,'@desc',idesc,icols,poolno=ipoolno)
        if (idesc > 0) then
          info(1) = -1  ! we will get what is present
        else
          idesc=1     ! one row per pool
          info(1) = 1 ! desc table does not exist; we will create it (one row per pool)
        endif
        info(2) = ipoolno
        CALL GETATDB('@DESC', -1, INFO, 2)
        rc = ODB_remove(ihandle, '@desc', poolno=ipoolno)
! update links
        do j=1, idesc
          ROBHDR(j, MLNK_DESC2FCDIAG(1)) = 0    ! offset
          ROBHDR(j, MLNK_DESC2FCDIAG(2)) = ihdr ! len
        enddo
        info(1) = 1
        CALL PUTATDB('@DESC', -1, INFO, 2) 
      endif 

! Create fcdiagnostic hdr-like table 
! First get (offset,len) of body table to be able to set links properly
       rc = ODB_select(ihandle,'update_fcdiag_links',isize,icols,poolno=ipoolno)
       if (isize > 0) then
         allocate(body_links(isize,0:icols)) 
         rc = ODB_get(ihandle,'update_fcdiag_links',body_links,isize,icols,poolno=ipoolno)
         colname(1)='LINKLEN(body)@hdr'
         colname(2)='LINKOFFSET(body)@hdr'
         rc = ODB_varindex(ihandle,'update_fcdiag_links',colname(:),idx=colidx(:))
         idx_len_body = colidx(1)
         idx_offset_body = colidx(2)
         rc = ODB_cancel(ihandle,'update_fcdiag_links',poolno=ipoolno)

         info(1) = ihdr
         info(2) = ipoolno
         rc = ODB_remove(ihandle, '@fcdiagnostic', poolno=ipoolno)
         CALL GETATDB('@FCDIAGNOSTIC',-1,INFO,2)
         do j=1, ihdr
           SATHDR(j,MDB_MAX_FCDIAG_AT_FCDIAG) = ifcdiag
           do jup = 1, nmxfcdiag
             SATHDR(j, MLNK_FCDIAG2FCDIAG_BODY(1, jup)) = body_links(j, idx_offset_body) ! offset
             SATHDR(j, MLNK_FCDIAG2FCDIAG_BODY(2, jup)) = body_links(j, idx_len_body) ! offset
           enddo
         enddo
         CALL PUTATDB('@FCDIAGNOSTIC', -1, INFO, 2)
         deallocate(body_links)
       endif

! Create fcdiagnostic_body tables (there are NFCDIAG tables to fill with NULL values)
      rc = ODB_getsize(ihandle,'@body',ibody,icols,poolno=ipoolno)


      do jup=1, nmxfcdiag
        CALL append_num(CLtblname, '@fcdiagnostic_body_', jup)
        rc = ODB_remove(ihandle, CLtblname, poolno=ipoolno)
        INFO(1) = ibody
        INFO(2) = ipoolno
        CALL GETATDB('@FCDIAGNOSTIC_BODY', jup, INFO, 2)
        CALL PUTATDB('@FCDIAGNOSTIC_BODY', jup, INFO, 2)
        rc = ODB_pack(ihandle, CLtblname, poolno=ipoolno)
      enddo

    endif ! ifcdiag > 0
  endif ! LMONITOR_OBSTATFC
enddo


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE init_odb_tables
