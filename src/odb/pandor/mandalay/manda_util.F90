!=================================================================================

SUBROUTINE manda_print(ihandle,dtname,ROBODY,knbval,knbvar,kpool)

USE PARKIND1, ONLY : JPIM, JPRD
USE YOMHOOK, ONLY : DR_HOOK, LHOOK
USE odb_module

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)         :: ihandle, knbval,knbvar,kpool
character(len=*), intent(in)  :: dtname
real(8), intent(in) :: ROBODY(knbval,0:knbvar)

INTEGER(KIND=JPIM) :: iret, ilen, j
INTEGER(KIND=JPIM) :: itype(knbvar)
character(len=maxvarlen) :: names(knbvar), types(knbvar), ftntypes(knbvar)
REAL(KIND=JPRD) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDA_PRINT',0,ZHOOK_HANDLE)

  ilen = 1 ! Space for initial blank (or colon)
  ilen = ilen + knbvar ! Space for ncols newlines (just if wrapcol = 1)

  iret = ODB_getnames(ihandle, dtname,'name', names(1:knbvar))
  iret = ODB_getnames(ihandle, dtname,'type', types(1:knbvar))
  iret = ODB_getnames(ihandle, dtname,'ftntype', ftntypes(1:knbvar))
  
  do j=1,knbvar
    if ( ftntypes(j)(1:7) == 'REAL(8)' .and.&
     &types(j)(1:7) == 'string ') then
      itype(j) = pstring%id
      ilen = ilen + pstring%len
    else if (ftntypes(j)(1:5) == 'REAL(') then
      itype(j) = preal%id
      ilen = ilen + preal%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.(&
     &types(j)(1:3) == 'hex'&
     &.or. types(j)(1:4) == 'bufr'&
     &.or. types(j)(1:4) == 'grib'&
     &)) then
      itype(j) = phex%id
      ilen = ilen + phex%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'yyyymmdd') then
      itype(j) = pyyyymmdd%id
      ilen = ilen + pyyyymmdd%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'hhmmss') then
      itype(j) = phhmmss%id
      ilen = ilen + phhmmss%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'Bitfield' ) then
      if (index(names(j),'.') == 0) then
        itype(j) = pbitf%id
        ilen = ilen + pbitf%len
      else
        itype(j) = puint%id
        ilen = ilen + puint%len
      endif
    else if (ftntypes(j)(1:8) == 'INTEGER(') then
      itype(j) = pint%id
      ilen = ilen + pint%len
    else
      itype(j) = punknown%id
      ilen = ilen + punknown%len
    endif
  enddo
  
  ilen = max(80,ilen)

  CALL manda_prtdata(ihandle,dtname,itype,names,ROBODY,knbval,knbvar,ilen,kpool)

  IF (LHOOK) CALL DR_HOOK('MANDA_PRINT',1,ZHOOK_HANDLE)

END SUBROUTINE manda_print

!=================================================================================

SUBROUTINE manda_prtdata(ihandle,dtname,itype,names,ROBODY,knbval,knbvar,ilen,kpool)

USE PARKIND1, ONLY : JPIM, JPRD
USE YOMHOOK, ONLY : DR_HOOK, LHOOK
USE odb_module
USE str, only : sadjustl, sadjustr
#define trimadjL(x) trim(sadjustl(x))

implicit none
INTEGER(KIND=JPIM), intent(in)          :: ihandle, knbval, knbvar, ilen, kpool
INTEGER(KIND=JPIM), intent(in)          :: itype(knbvar)
character(len=*), intent(in)   :: dtname, names(knbvar)
real(8), intent(in)            :: ROBODY(knbval,0:knbvar)

character(len=40) buf
INTEGER(KIND=JPIM), parameter :: idata_col_def = 7 ! Bits == 111
INTEGER(KIND=JPIM) :: idata_col, nbtot
INTEGER(KIND=JPIM) :: i, j, jj, idot, iret, iexp, ipar, iat, tmp
INTEGER(KIND=JPIM) :: jsta, jend, nlines, il0
INTEGER(KIND=JPIM) :: k, kinc(1:knbvar), ib, ich, iline
logical has_members, ok
character(len= 8) cdate
character(len=10) ctime
character(len=20) ctmp
character(len=*), parameter :: colon   = ':'
character(len=*), parameter :: space   = ' '
character(len=*), parameter :: null    = char(0)
character(len=*), parameter :: newline = char(10)
character(len=ilen) cline(5+knbval)
CHARACTER (LEN = 13) :: ficname
logical, allocatable :: LLskip_this(:)
INTEGER(KIND=JPIM), allocatable :: ctrlw(:)
REAL(KIND=JPRD) :: ZHOOK_HANDLE

SAVE nbtot

IF (LHOOK) CALL DR_HOOK('MANDA_PRTDATA',0,ZHOOK_HANDLE)

if (kpool == 0) then
  CALL cODB_openprt('fic_odb.lst',0,iret)
else
  write(ficname,'(''fic_odb'',i2.2,''.lst'')') kpool 
  CALL cODB_openprt(ficname,0,iret)
endif
CALL cODB_sqlprint(ihandle, dtname, iret)
nbtot=0

CALL DATE_AND_TIME(cdate, ctime)

iline = 1
write(cline(iline),'(a)')&
     &colon//' '//'VIEW'//'="'//&
     &trimadjL(dtname)//&
     &'" on '//trim(cdate)//' at '//trim(ctime(1:6))

has_members = .FALSE.

jsta = 1
jend = knbvar

CALL util_igetenv('ODB_PRINT_DATA_COL', idata_col_def, idata_col)
allocate(LLskip_this(jsta:jend))
LLskip_this(jsta:jend) = .FALSE.

!--   Print variable names (w/o member names, though)
iline = 2
cline(iline) = colon

k = 1
do j=jsta,jend
  if (itype(j) == pdbidx%id) then
    kinc(j) = pdbidx%len
  else if (itype(j) == pint%id) then
    kinc(j) = pint%len
  else if (itype(j) == puint%id) then
    kinc(j) = puint%len
  else if (itype(j) == preal%id) then
    kinc(j) = preal%len
  else if (itype(j) == pstring%id) then
    kinc(j) = pstring%len
  else if (itype(j) == pbitf%id) then
    kinc(j) = pbitf%len
    if (IAND(idata_col,8) /= 8) then ! Check for 4th bit = 1 ?
      LLskip_this(j) = .TRUE.
      cycle
    endif
  else if (itype(j) == phex%id) then
    kinc(j) = phex%len
  else if (itype(j) == pyyyymmdd%id) then
    kinc(j) = pyyyymmdd%len
  else if (itype(j) == phhmmss%id) then
    kinc(j) = phhmmss%len
  else
    kinc(j) = punknown%len
  endif
  buf = trimadjL(names(j))
  iat = index(buf,'@')
  if (iat > 0) buf(iat:) = ' '
  if (itype(j) == puint%id) then
    idot = index(buf,'.')
    if (idot > 0) buf(idot:) = ' '
    has_members = has_members .or. (idot > 0)
  endif
  if (buf(1:11) == 'LINKOFFSET(') then
    if (IAND(idata_col,4) /= 4) then ! Check for 3rd bit = 1 ?
      LLskip_this(j) = .TRUE.
      cycle
    endif
    buf(1:11) = ' '
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = ' '
    buf = 'OFF_'//trimadjL(buf)
  else if (buf(1:8) == 'LINKLEN(') then
    if (IAND(idata_col,2) /= 2) then ! Check for 2nd bit = 1 ?
      LLskip_this(j) = .TRUE.
      cycle
    endif
    buf(1:8) = ' '
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = ' '
    buf = 'LEN_'//trimadjL(buf)
  endif
  if (IAND(idata_col,1) /= 1) then ! Check for 1st bit = 1 ?
    LLskip_this(j) = .TRUE.
    cycle
  endif
  cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
  cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
  k = k + kinc(j)
enddo

iline = 3
if (has_members) then
!--   Bitfield members present ==> print member names
  cline(iline) = colon
  k = 1
  do j=jsta,jend
    if (LLskip_this(j)) cycle
    if (itype(j) == puint%id) then
      buf = trimadjL(names(j))
      idot = index(buf,'.')
      if (idot > 0) then
        buf(:idot) = ' '
        buf = '.'//trimadjL(buf)
        iat = index(buf,'@')
        if (iat > 0) buf(iat:) = ' '
      else
        buf = ' '
      endif
    else
      buf = ' '
    endif
    cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
    cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
    k = k + kinc(j)
  enddo
else
  cline(iline) = null ! ==> This line will not be printed at all
endif

!--   Print TABLE names the variables belong to
iline = 4
cline(iline) = colon
k = 1
do j=jsta,jend
  if (LLskip_this(j)) cycle
  buf = trimadjL(names(j))
  iat = index(buf,'@')
  if (iat > 0) then
    buf(:iat) = ' '
    buf = '@'//trimadjL(buf)
  endif
  cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
  cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
  k = k + kinc(j)
enddo

!--   Handle underline
iline = 5
cline(iline) = cline(iline-1)
do j=2,ilen
  if (cline(iline)(j:j) /= ' ') cline(iline)(j:j) = '='
enddo

do i=1,knbval
  iline = iline + 1
  k = 1
  cline(iline) = space
  do j=jsta,jend
    if (LLskip_this(j)) cycle
    buf = ' '
    if (itype(j) == pdbidx%id) then
       write(buf,fmt=pdbidx%fmt) ctrlw(i)
    else if (itype(j) == pint%id) then
      if (abs(ROBODY(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') ROBODY(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = ' '
      endif
    else if (itype(j) == puint%id) then
      if (abs(ROBODY(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') ROBODY(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = ' '
      endif
    else if (itype(j) == preal%id) then
      if (abs(ROBODY(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=preal%fmt) ROBODY(i,j)
        buf = trim(sadjustl(buf))
        iexp = scan(trim(buf),'eE')
        if (iexp == 0) then
          do jj=len_trim(buf),1,-1
            if ( buf(jj:jj) /= '0' ) exit
            buf(jj:jj) = ' '
          enddo
          buf = trim(sadjustl(buf))
          idot = index(buf,'. ')
          if (idot > 0) buf(idot:) = ' '
        endif
      endif
    else if (itype(j) == pstring%id) then
      write(buf, fmt=pstring%fmt) ROBODY(i,j)
      do ib=1,kinc(j)
        ich = ichar(buf(ib:ib))
        ok = (ich >= 32.and. ich <= 126)
        if (.not. ok) buf(ib:ib) = '?'
      enddo
    else if (itype(j) == pbitf%id) then
      CALL cODB_d2u(ROBODY(i,j), tmp)
      write(buf, fmt=pbitf%fmt) tmp
    else if (itype(j) == phex%id) then
      CALL cODB_d2u(ROBODY(i,j), tmp)
      write(buf, fmt=phex%fmt) tmp
    else if (itype(j) == pyyyymmdd%id) then
      if (abs(ROBODY(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=pyyyymmdd%fmt) int(ROBODY(i,j))
      endif
    else if (itype(j) == phhmmss%id) then
      if (abs(ROBODY(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=phhmmss%fmt) int(ROBODY(i,j))
      endif
    else
      write(buf, fmt=punknown%fmt)
    endif

    cline(iline)(k+1:k+kinc(j)) = trim(sadjustl(buf))
    cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))

    k = k + kinc(j)
    if (j < jend .and. mod(j,wrapcol) == 0) then
      cline(iline)(k+1:k+1) = newline
      k = k + 1
    endif
  enddo
enddo

nlines = 0
il0=1
if (kpool /= 0) il0=6
do iline=il0,size(cline)
  if (cline(iline)(1:1) /= null) then
    CALL cODB_lineprt(trim(cline(iline))//newline, iret)
    nlines = nlines + 1
  endif
enddo

if (allocated(LLskip_this)) deallocate(LLskip_this)
if (allocated(ctrlw))       deallocate(ctrlw)

nbtot=nbtot+knbval
!x if( kpool <= 0) then
  write(cline(1),'('': nb de lignes = '',i10)') nbtot
  CALL cODB_lineprt(trim(cline(1))//newline, iret)
  CALL cODB_closeprt(iret)
!x endif

#undef trimadjL
IF (LHOOK) CALL DR_HOOK('MANDA_PRTDATA',1,ZHOOK_HANDLE)

END SUBROUTINE manda_prtdata

!=================================================================================
