#ifdef RS6K
@PROCESS NOEXTCHK
#endif
MODULE odbutil

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE odbshared ! The shared (internal) stuff
USE odbmp ! The message passing module
USE str, only : toupper, tolower, sadjustl, sadjustr
USE odbsort, only : keysort

IMPLICIT NONE
SAVE
PRIVATE

#ifndef USE_CTRIM
#define ctrim(x) x
#define CTRIM(x) x
#endif

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

INTERFACE ODB_setval
MODULE PROCEDURE & 
  & ODB_dsetval, ODB_isetval
END INTERFACE

INTERFACE ODB_duplchk
MODULE PROCEDURE & 
  & ODB_iduplchk, ODB_dduplchk
END INTERFACE

INTERFACE duplchk0
MODULE PROCEDURE & 
  & iduplchk0, dduplchk0
END INTERFACE

INTERFACE ODB_groupify
MODULE PROCEDURE & 
  & ODB_igroupify, ODB_dgroupify
END INTERFACE

INTERFACE ODB_tolsearch
MODULE PROCEDURE & 
  & ODB_itolsearch, ODB_dtolsearch
END INTERFACE

INTERFACE ODB_binsearch
MODULE PROCEDURE & 
  & ODB_ibinsearch, ODB_dbinsearch
END INTERFACE

INTERFACE ODB_aggregate
MODULE PROCEDURE & 
  & ODB_iaggregate, ODB_daggregate
END INTERFACE

public :: ODB_getnames
public :: ODB_varindex
public :: ODB_getprecision
public :: ODB_setval
public :: ODB_getval
public :: ODB_varexist
public :: ODB_poolinfo
public :: ODB_duplchk
public :: ODB_groupify
public :: ODB_tolsearch
public :: ODB_binsearch
public :: ODB_aggregate
public :: ODB_twindow
public :: ODB_tdiff
public :: ODB_analysis_datetime
public :: ODB_get_update_info
public :: ODB_sortkeys
public :: ODB_io_method
public :: ODB_has_select_distinct

CONTAINS

FUNCTION ODB_poolinfo(handle, poolids) RESULT(rc)
implicit none
INTEGER(KIND=JPIM), intent(in)            :: handle
INTEGER(KIND=JPIM), intent(out), optional :: poolids(:)
INTEGER(KIND=JPIM) :: rc, j, jj
INTEGER(KIND=JPIM), allocatable :: ids(:)
rc = 0
if (check(handle, 'ODB_poolinfo')) then
  rc = db(handle)%glbNpools ! Global no. of pools

  if (present(poolids)) then
    allocate(ids(rc))
    jj = 0
    do j=1,rc
      if (ODBMP_physproc(j) == ODBMP_myproc) then
        jj = jj + 1
        ids(jj) = j
      endif
    enddo
    do j=1,rc
      if (ODBMP_physproc(j) /= ODBMP_myproc) then
        jj = jj + 1
        ids(jj) = j
      endif
    enddo

    do j=1,min(rc,size(poolids))
      poolids(j) = ids(j)
    enddo
    deallocate(ids)

!---  Note: Return now local no. of pools, the first entries in poolids
    rc = db(handle)%locNpools
  endif
endif
END FUNCTION ODB_poolinfo



FUNCTION ODB_twindow(&
     &target_date,&
     &target_time,&
     &analysis_date,&
     &analysis_time,&
     &left_margin,&
     &right_margin)&
     &RESULT(rc)
INTEGER(KIND=JPIM), intent(in) :: target_date, target_time
INTEGER(KIND=JPIM), intent(in) :: analysis_date, analysis_time
INTEGER(KIND=JPIM), intent(in) :: left_margin, right_margin
INTEGER(KIND=JPIM) :: rc
CALL cODB_twindow(&
     &target_date, target_time,&
     &analysis_date, analysis_time,&
     &left_margin, right_margin,&
     &rc)
END FUNCTION ODB_twindow



FUNCTION ODB_tdiff(&
     &target_date,&
     &target_time,&
     &analysis_date,&
     &analysis_time)&
     &RESULT(rc)
INTEGER(KIND=JPIM), intent(in) :: target_date, target_time
INTEGER(KIND=JPIM), intent(in) :: analysis_date, analysis_time
INTEGER(KIND=JPIM) :: rc
CALL cODB_tdiff(target_date, target_time,analysis_date, analysis_time,rc)
END FUNCTION ODB_tdiff



SUBROUTINE ODB_analysis_datetime(handle, andate, antime)
INTEGER(KIND=JPIM), intent(in) :: handle, andate, antime
INTEGER(KIND=JPIM) :: rc
if (check(handle, 'ODB_analysis_datetime')) then
  rc = ODB_twindow(andate, antime, andate, antime, 0, 0)
  if (rc /= 1) then
    write(0,*)'*** Warning: Attempt to change analysis date/time failed'
    write(0,*) 'Wrong analysis date: ',andate,' and/or time ',antime
  else
    db(handle)%analysisDT(0) = andate
    db(handle)%analysisDT(1) = antime
  endif
endif
END SUBROUTINE ODB_analysis_datetime



FUNCTION ODB_getnames(handle, dtname, mode, outnames) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)         :: handle
character(len=*), intent(in)  :: dtname, mode
character(len=*), intent(out), optional :: outnames(:)
INTEGER(KIND=JPIM) :: rc
character(len=maxstrlen) CL_str
INTEGER(KIND=JPIM) :: what, j, istart, iend, ilen
logical LL_alltables, LL_cached
rc = 0
if ( mode == 'type'      .or. &
     mode == 'ctype'     .or. &
     mode == 'datatype' ) then
  what = 1
else if (mode == 'name' .or. mode == 'varname') then
  what = 2
else if (mode == 'table' .or. mode == 'tablename') then
  what = 3
else if (mode == 'view' .or. mode == 'viewname') then
  what = 4
else if (mode == 'sql' .or. mode == 'sqlname') then
  what = 4
else if (mode == 'query' .or. mode == 'queryname') then
  what = 4
else if (mode == 'ftntype' .or. mode == 'ftndatatype') then
  what = 11
else if (mode == 'exttype'      .or. &
         mode == 'extctype'     .or. &
         mode == 'extdatatype' ) then
  what = 101
else if (mode == 'extname' .or. mode == 'extvarname') then
  what = 102
else if (mode == 'extftntype' .or. mode == 'extftndatatype') then
  what = 111
else
  what = 0
endif

if (check(handle, 'ODB_getnames')) then
  LL_alltables = .FALSE.
  LL_cached = .FALSE.
  if (len(dtname) >= 1) then
    LL_alltables = (dtname(1:1) == '*' .AND. what == 3)
    LL_cached = LL_alltables .AND. associated(db(handle)%ctables)
  endif
  if (present(outnames)) then
!    CL_str = ' '
    if (LL_cached) then
      rc = db(handle)%ntables
    else
      CALL codb_strblank(CL_str) ! faster initialization
      CALL fODB_checkviewreg(handle, ctrim(dtname), rc)
      CALL cODB_getnames(handle, ctrim(dtname), what, CL_str, ilen, rc)
    endif
    if (rc < 0) then
      CALL ODB_abort('ODB_getnames',&
       &'Internal error: Cannot fit names(mode='//&
       &trim(mode)//&
       &') of VIEW/TABLE="'//trim(dtname)//&
       &'" into the array',&
       &rc)
      return
    endif
    if (rc > size(outnames)) then
      CALL ODB_abort('ODB_getnames',&
       &'Require more space for output names(mode='//&
       &trim(mode)//&
       &') of VIEW/TABLE="'//trim(dtname)//'"',&
       &rc)
      return
    endif
  else ! Just get the dimension/size
    if (LL_cached) then
      rc = db(handle)%ntables
    else
      CALL fODB_checkviewreg(handle, ctrim(dtname), rc)
      CALL cODB_getnames(handle, ctrim(dtname), what, '', ilen, rc)
    endif
    if (rc < 0) then
      CALL ODB_abort('ODB_getnames',&
       &'Internal error: with mode='//&
       &trim(mode)//&
       &') of VIEW/TABLE="'//trim(dtname)//&
       &'"',&
       &rc)
      return
    endif
!--   Yes, this is indeed correct: 
!     -- Just return the no. elems needed for outnames(:)
    return
  endif
  if (LL_cached) then
    do j=1,min(rc,size(outnames))
      outnames(j) = db(handle)%ctables(j)
    enddo
  else
    iend = 1
    do j=1,min(rc,size(outnames))
      istart = iend + 1
      iend = iend + index(CL_str(istart:),'/')
      outnames(j) = CL_str(istart:iend-1)
    enddo
    if (LL_alltables .AND. rc == db(handle)%ntables) then
      allocate(db(handle)%ctables(rc))
      iend = 1
      do j=1,rc
        istart = iend + 1
        iend = iend + index(CL_str(istart:),'/')
        db(handle)%ctables(j) = CL_str(istart:iend-1)
      enddo
    endif
  endif
endif
END FUNCTION ODB_getnames



FUNCTION ODB_varindex(handle, dtname, names, idx) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)         :: handle
character(len=*), intent(in)  :: dtname
character(len=*), intent(in)  :: names(:)
INTEGER(KIND=JPIM), intent(out)        :: idx(:)
INTEGER(KIND=JPIM), parameter :: what = 2
INTEGER(KIND=JPIM) :: rc
character(len=len(names)) CL_names
character(len=maxstrlen) CL_str
character(len=30) CL_tmp
INTEGER(KIND=JPIM) :: i, j, ncols, ncols_idx
INTEGER(KIND=JPIM) :: i1
INTEGER(KIND=JPIM) :: jleft, jright, number, ilen
INTEGER(KIND=JPIM), allocatable :: istart(:), iend(:)
logical is_table

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

rc = 0
if (check(handle, 'ODB_varindex')) then
!  CL_str = ' '
  CALL codb_strblank(CL_str) ! faster initialization
  CALL fODB_checkviewreg(handle, ctrim(dtname), rc)
  CALL cODB_getnames(handle, ctrim(dtname), what, CL_str, ilen, rc)
  if (rc <= 0) then
    CALL ODB_abort('ODB_varindex',&
     &'Internal error: Cannot fit names'//&
     &' of VIEW/TABLE="'//trim(dtname)//&
     &'" into the array',&
     &rc)
    return
  endif
  ncols = rc
  allocate(istart(ncols))
  allocate(iend(0:ncols))
  iend(0) = 0
  do j=1,ncols
    istart(j) = iend(j-1) + 2
    iend(j) = istart(j) + index(CL_str(istart(j):),'/') - 2
  enddo

  idx(:) = 0
  ncols_idx = min(size(names), size(idx))
  rc = 0

  do i=1,ncols_idx
    CL_names = trimadjL(names(i))

! check for '[<number>]' and convert it to '_<number>'
    jleft = index(CL_names,'[')
    if (jleft > 1) then
       jright = index(CL_names,']', back=.TRUE.)
       if (jright > jleft + 1) then
          read(CL_names(jleft+1:jright-1),*,err=987,end=987) number
       else if (jright == jleft + 1) then
          number = 0
       else
          goto 987
       endif
       if (number < 0) then
          write(CL_tmp,*) -number
          CL_names = CL_names(1:jleft-1)//'__'//&
            trimadjL(CL_tmp) &
            //CL_names(jright+1:)
       else
          write(CL_tmp,*) number
         CL_names = CL_names(1:jleft-1)//'_'//&
            trimadjL(CL_tmp) &
            //CL_names(jright+1:)
       endif
    endif

 987  continue
    i1 = index(CL_names,'(')
    if (i1 == 0) then
      i1 = 1
    else
      CALL toupper(CL_names(1:i1-1))
    endif
    CALL tolower(CL_names(i1:))

    LOOP: do j=1,ncols
      if ( CL_names == CL_str(istart(j):iend(j)) .or.&
       &(is_table .and.&
       &trim(CL_names)//'@'//trim(dtname(2:)) ==&
       &CL_str(istart(j):iend(j)))) then
        rc = rc + 1
        idx(i) = j
        exit LOOP
      endif
    enddo LOOP
  enddo

  deallocate(istart)
  deallocate(iend)
endif
END FUNCTION ODB_varindex



FUNCTION ODB_getprecision(handle, dtname, maxbits, anyflp)RESULT(rc)
INTEGER(KIND=JPIM), intent(in)         :: handle
INTEGER(KIND=JPIM), intent(out)        :: maxbits
logical, intent(out)          :: anyflp
character(len=*), intent(in)  :: dtname
INTEGER(KIND=JPIM) :: rc, ianyflp
rc = 0
anyflp = .FALSE.
maxbits = 0
if (check(handle, 'ODB_getprecision')) then
  CALL cODB_getprecision(handle, ctrim(dtname), maxbits, ianyflp, rc)
  if (rc <= 0) then
    CALL ODB_abort('ODB_getprecision',&
     &'Internal error: Cannot get precision'//&
     &' of VIEW/TABLE="'//trim(dtname)//&
     &'" into the array',&
     &rc)
    return
  endif
  anyflp = (ianyflp > 0)
endif
END FUNCTION ODB_getprecision



FUNCTION ODB_dsetval(handle, varname, newvalue, viewname)RESULT(oldvalue)
implicit none
INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: varname
REAL(KIND=JPRB), intent(in)              :: newvalue
character(len=*), intent(in), optional :: viewname
REAL(KIND=JPRB) :: oldvalue
INTEGER(KIND=JPIM) :: rc
oldvalue = 0
if (check(handle, 'ODB_dsetval')) then
  if (present(viewname)) then
    CALL fODB_checkviewreg(handle, ctrim(viewname), rc)
    CALL cODB_setval(&
     &ctrim(db(handle)%name), ctrim(varname), ctrim(viewname),&
     &newvalue, oldvalue)
  else
    CALL cODB_setval(&
     &ctrim(db(handle)%name), ctrim(varname), ctrim(''),&
     &newvalue, oldvalue)
  endif
endif
END FUNCTION ODB_dsetval



FUNCTION ODB_isetval(handle, varname, newvalue_in, viewname)RESULT(oldvalue)
implicit none
INTEGER(KIND=JPIM), intent(in)            :: handle
character(len=*), intent(in)     :: varname
INTEGER(KIND=JPIM), intent(in)            :: newvalue_in
character(len=*), intent(in), optional :: viewname
REAL(KIND=JPRB) :: newvalue
INTEGER(KIND=JPIM) :: oldvalue
oldvalue = 0
if (check(handle, 'ODB_isetval')) then
  newvalue = newvalue_in
  oldvalue = ODB_setval(handle, varname, newvalue, viewname)
endif
END FUNCTION ODB_isetval



FUNCTION ODB_getval(handle, varname, viewname) RESULT(value)
implicit none
INTEGER(KIND=JPIM), intent(in)         :: handle
character(len=*), intent(in)  :: varname
character(len=*), intent(in), optional :: viewname
REAL(KIND=JPRB) :: value
INTEGER(KIND=JPIM) :: rc
value = 0
if (check(handle, 'ODB_getval')) then
  if (present(viewname)) then
    CALL fODB_checkviewreg(handle, ctrim(viewname), rc)
    CALL cODB_getval(ctrim(db(handle)%name), ctrim(varname), ctrim(viewname),value)
  else
    CALL cODB_getval(ctrim(db(handle)%name), ctrim(varname), ctrim('')      ,value)
  endif
endif
END FUNCTION ODB_getval



FUNCTION ODB_varexist(handle, varname, viewname) RESULT(exist)
implicit none
INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: varname
character(len=*), intent(in), optional :: viewname
REAL(KIND=JPRB) :: oldvalue, tmpvalue, testvalue
logical exist
exist = .FALSE.
if (check(handle, 'ODB_varexist')) then
  tmpvalue = 1998
  oldvalue = ODB_setval(handle, varname, tmpvalue, viewname)
  testvalue = ODB_getval(handle, varname, viewname)
  exist = (tmpvalue == testvalue)
  tmpvalue = ODB_setval(handle, varname, oldvalue, viewname)
endif
END FUNCTION ODB_varexist



FUNCTION ODB_get_update_info(handle, dtname, colput) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)         :: handle
character(len=*), intent(in)  :: dtname
logical, intent(out)          :: colput(:)
INTEGER(KIND=JPIM) :: can_update(size(colput))
INTEGER(KIND=JPIM) :: rc, ncols
REAL(KIND=JPRB) ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ODB:ODB_GET_UPDATE_INFO',0,ZHOOK_HANDLE)
rc = 0
colput(:) = .FALSE. ! be conservative on this
if (check(handle, 'ODB_get_update_info')) then
  ncols = size(colput)
  can_update(:) = 0
  CALL cODB_update_info(handle, ctrim(dtname), ncols, can_update, rc)
  if (ncols >=1 .and. ncols <= size(colput)) then
    colput(1:ncols) = (can_update(1:ncols) == 1)
  endif
endif
99999 continue
IF (LHOOK) CALL DR_HOOK('ODB:ODB_GET_UPDATE_INFO',1,ZHOOK_HANDLE)
END FUNCTION ODB_get_update_info

FUNCTION ODB_sortkeys(handle, dtname, keys) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)  :: handle
character(len=*), intent(in)    :: dtname
INTEGER(KIND=JPIM),intent(out) , optional :: keys(:)
INTEGER(KIND=JPIM) rc, idummy_arr(0)
REAL(KIND=JPRB) ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ODB:ODB_SORTKEYS',0,ZHOOK_HANDLE)
rc = 0
if (check(handle, 'ODB_sortkeys',abort=.FALSE.)) then
  if (present(keys)) then
    if (size(keys) > 0) then
      CALL cODB_sortkeys(handle, dtname, size(keys), keys(1), rc)
    endif
  else
    CALL cODB_sortkeys(handle, dtname, 0, idummy_arr, rc)
  endif
endif
IF (LHOOK) CALL DR_HOOK('ODB:ODB_SORTKEYS',1,ZHOOK_HANDLE)
END FUNCTION ODB_sortkeys

FUNCTION ODB_io_method(handle) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)  :: handle
INTEGER(KIND=JPIM) rc
REAL(KIND=JPRB) ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ODB:ODB_IO_METHOD',0,ZHOOK_HANDLE)
rc = 1
if (check(handle, 'ODB_io_method',abort=.FALSE.)) then
  rc = db(handle)%io_method
endif
IF (LHOOK) CALL DR_HOOK('ODB:ODB_IO_METHOD',1,ZHOOK_HANDLE)
END FUNCTION ODB_io_method

FUNCTION ODB_has_select_distinct(handle, dtname) RESULT(has_select_distinct)
INTEGER(KIND=JPIM), intent(in)  :: handle
character(len=*), intent(in)    :: dtname
logical has_select_distinct, is_table
INTEGER(KIND=JPIM) view_info(1), nview_info
REAL(KIND=JPRB) ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ODB:ODB_HAS_SELECT_DISTINCT',0,ZHOOK_HANDLE)
has_select_distinct = .FALSE.
if (check(handle, 'ODB_has_select_distinct',abort=.FALSE.)) then
  is_table = .FALSE.
  if (len(dtname) >= 1) is_table = (dtname(1:1) == '@')
  if (is_table) then
    has_select_distinct = .FALSE.
  else
    nview_info = 0
    view_info(:) = 0
    CALL cODB_get_view_info(handle, ctrim(dtname), view_info(1), size(view_info), nview_info)
    has_select_distinct = (nview_info >= 1 .AND. view_info(1) > 0)
  endif
endif
IF (LHOOK) CALL DR_HOOK('ODB:ODB_HAS_SELECT_DISTINCT',1,ZHOOK_HANDLE)
END FUNCTION ODB_has_select_distinct


#undef INT_VERSION
#undef REAL_VERSION

#define INT_VERSION 4
#include "fodbutil.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "fodbutil.h"
#undef REAL_VERSION

END MODULE odbutil
