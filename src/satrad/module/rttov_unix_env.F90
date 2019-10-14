! Description:
!> @file
!!   Wraps non-portable features and other useful functions
!
!> @brief
!!   Wraps non-portable features and other useful functions
!!
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2015, EUMETSAT, All Rights Reserved.
!
MODULE rttov_unix_env

!#ifdef RTTOV_USE_F90_UNIX_ENV
!  USE f90_unix_env
!  USE f90_unix_proc
!  USE f90_unix_errno
!#endif

  USE parkind1, ONLY : jpim, jprb, jplm

  ! IMPLICIT NONE not specified at module level because pgf90 complains that
  ! iargc is unknown.

CONTAINS

  SUBROUTINE rttov_getenv(key, val)
    CHARACTER(LEN=*), INTENT(IN) :: key
    CHARACTER(LEN=*), INTENT(OUT) :: val
#ifdef RTTOV_USE_F90_UNIX_ENV
    INTEGER(error_kind) :: errno
    CALL getenv(key, val, errno=errno)
    IF (errno .NE. 0) THEN
      val = ""
    ENDIF
#else
    CALL getenv(key, val)
#endif
<<<<<<< HEAD
End Subroutine


Integer(Kind=jpim) Function rttov_iargc()
  rttov_iargc = iargc()
End Function

Subroutine rttov_getarg( key, val )
  Integer(Kind=jpim), Intent(in) :: key
  Character(Len=*), Intent(out) :: val
  Call getarg( Int(key,selected_int_kind(9)), val )
End Subroutine

Subroutine rttov_exit( status )
  Integer(Kind=jpim), Intent(in) :: status
  Call exit( Int(status,selected_int_kind(9)) )
End Subroutine

Subroutine rttov_mkdir( path )
  Character(len=*), Intent(in) :: path
  Call system( "mkdir -p " // Trim(path) )
End Subroutine

Character*256 Function rttov_dirname( path )
  Character(len=*), Intent(in) :: path
  
  Integer(Kind=jpim) :: i
  rttov_dirname = ""
  i = Len( Trim( path ) ) - 1
  Do
    If( i .le. 0 ) Return
    If( path(i:i) .eq. '/' ) Exit
    i = i - 1
  EndDo
  rttov_dirname = path(1:i)
End Function

Character*256 Function rttov_basename( path )
  Character(len=*), Intent(in) :: path
  
  Integer(Kind=jpim) :: i
  rttov_basename = ""
  i = Len( Trim( path ) ) - 1
  Do
    If( i .le. 0 ) Then
      i = 0
      Exit
    EndIf
    If( path(i:i) .eq. '/' ) Exit
    i = i - 1
  EndDo
  rttov_basename = path(i+1:)
End Function

elemental subroutine rttov_lower_case(ous,ins)
! convert a word to lower case
character (len=*) , intent(out) :: ous
character (len=*) , intent(in) :: ins
integer :: i,ic,nlen
nlen = len(ins)
ous = ''
do i=1,nlen
   ic = ichar(ins(i:i))
   if (ic >= 65 .and. ic < 90) then
     ous(i:i) = char(ic+32)
   else
     ous(i:i) = ins(i:i)
   endif
end do
end subroutine rttov_lower_case 

elemental subroutine rttov_upper_case(ous,ins)
! convert a word to upper case
character (len=*) , intent(out) :: ous
character (len=*) , intent(in) :: ins
integer :: i,ic,nlen
nlen = len(ins)
ous = ''
do i=1,nlen
   ic = ichar(ins(i:i))
   if (ic >= 97 .and. ic < 122) then
     ous(i:i) = char(ic-32)
   else
     ous(i:i) = ins(i:i)
   endif
end do
end subroutine rttov_upper_case 

logical(Kind=jplm) function rttov_isalpha(c)
character, intent(in) :: c

rttov_isalpha = ((c.ge.'a').and.(c.le.'z'))&
            .or.((c.ge.'A').and.(c.le.'Z'))

end function

logical(Kind=jplm) function rttov_isdigit(c)
character, intent(in) :: c

rttov_isdigit = (c.ge.'0').and.(c.le.'9')

end function

subroutine rttov_date_and_time( vl )
integer(kind=jpim), intent(out) :: vl(8)
!
integer :: vlx(8)

  call date_and_time( values = vlx )
  
  vl = vlx
end subroutine

subroutine rttov_cpu_time( t )
  real, intent(out) :: t
  call cpu_time( t )
end subroutine

subroutine rttov_countlines( nlines, f, err )
integer(kind=jpim), intent(out) :: nlines
character*(*), intent(in) :: f
integer(kind=jpim), intent(out) :: err
character*32 :: str

nlines = 0
open( 77, file = f, err = 888 )

do 
  read( 77, *, err = 888, end = 777 ) str
  nlines = nlines + 1
enddo

777 continue

close( 77 )

return
888 continue
  err = 1_jpim
end subroutine

Integer(Kind=jpim) Function Rttov_CountWords( s )
  Implicit None
  Character(len=*), Intent(in) :: s
  Integer(Kind=jpim) :: n, i, l
  Logical(Kind=jplm) :: in
  n = 0_jpim
  in = .false.
  l = Len( Trim( s ) )
  Do i = 1, l
    If( s(i:i) .eq. ' ' ) Then
      in = .false.
    Else If( .not. in ) Then
      n = n + 1
      in = .true.
    EndIf
  EndDo
  Rttov_CountWords = n
End Function


subroutine rttov_banner( lun, text, err )

  integer(kind=jpim), intent(in) :: lun
  character*(*),      intent(in) :: text(:)
  integer(kind=jpim), intent(out) :: err

  integer(kind=jpim), parameter :: xcol = 8_jpim
  character*(*),      parameter :: cstar = '**********'

  integer(kind=jpim) :: ln, il, nl, ic, nc1, nc2, kc

  err = 0

  ln = len( text(1) )
  nl = size( text )

  do ic = 1, xcol
    write( lun, '(a)', advance = 'no', err = 888 ) cstar
  enddo
  write( lun, *, err = 888 )

  kc = xcol * 10 - 2 - ln

  if( kc .lt. 0 ) then
    ln = xcol * 10 - 2
    kc = 0
  endif

  nc1 = kc / 2
  nc2 = kc - nc1

  do il = 1, nl + 2
    write( lun, '(a)', advance = 'no', err = 888 ) '*'
    if( ( il .eq. 1 ) .or. ( il .eq. nl + 2 ) ) then
      do ic = 1, xcol * 10 - 2
        write( lun, '(" ")', advance = 'no', err = 888 )
      enddo
    else
      do ic = 1, nc1
        write( lun, '(" ")', advance = 'no', err = 888 )
      enddo
      write( lun, '(a)', advance = 'no', err = 888 ) text(il-1)(1:ln)
      do ic = 1, nc2
        write( lun, '(" ")', advance = 'no', err = 888 )
      enddo
    endif
    write( lun, '(a)', advance = 'no', err = 888 ) '*'
    write( lun, *, err = 888 )
  enddo

  do ic = 1, xcol
    write( lun, '(a)', advance = 'no', err = 888 ) cstar
  enddo
  write( lun, *, err = 888 )


  return
888  continue
  err = 1_jpim
  
end subroutine

subroutine rttov_unlink( f, err )
character*(*), intent(in) :: f
integer(Kind=jpim), intent(out) :: err
err = 0
open(77, file = f, iostat = err )
if( err .ne. 0 ) return
close(77, status = 'delete', iostat = err)
end subroutine
End Module
=======
  END SUBROUTINE

  INTEGER(KIND=jpim) FUNCTION rttov_iargc()
    rttov_iargc = iargc()
  END FUNCTION

  SUBROUTINE rttov_getarg(key, val)
    INTEGER(KIND=jpim), INTENT(IN)  :: key
    CHARACTER(LEN=*),   INTENT(OUT) :: val
    CALL getarg(INT(key, SELECTED_INT_KIND(9)), val)
  END SUBROUTINE

  SUBROUTINE rttov_exit(status)
    INTEGER(KIND=jpim), INTENT(IN) :: status
    CALL exit(INT(status, SELECTED_INT_KIND(9)))
  END SUBROUTINE

  SUBROUTINE rttov_mkdir(path)
    CHARACTER(LEN=*), INTENT(IN) :: path
    CALL system("mkdir -p "//TRIM(path))
  END SUBROUTINE

  CHARACTER(LEN=256) FUNCTION rttov_dirname(path)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: path

    INTEGER(KIND=jpim) :: i
    rttov_dirname = ""
    i = LEN(TRIM(path)) - 1
    DO
      IF (i .LE. 0) RETURN
      IF (path(i:i) .EQ. '/') EXIT
      i = i - 1
    ENDDO
    rttov_dirname = path(1:i)
  END FUNCTION

  CHARACTER(LEN=256) FUNCTION rttov_basename(path)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: path

    INTEGER(KIND=jpim) :: i
    rttov_basename = ""
    i = LEN(TRIM(path)) - 1
    DO
      IF (i .LE. 0) THEN
        i = 0
        EXIT
      ENDIF
      IF (path(i:i) .EQ. '/') EXIT
      i = i - 1
    ENDDO
    rttov_basename = path(i+1:)
  END FUNCTION

  ELEMENTAL SUBROUTINE rttov_lower_case(ous, ins)
    ! convert a word to lower case
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(OUT) :: ous
    CHARACTER(LEN=*), INTENT(IN)  :: ins
    INTEGER :: i, ic, nlen
    nlen = LEN(ins)
    ous = ''
    DO i = 1, nlen
      ic = ICHAR(ins(i:i))
      IF (ic >= 65 .AND. ic < 90) THEN
        ous(i:i) = CHAR(ic+32)
      ELSE
        ous(i:i) = ins(i:i)
      ENDIF
    ENDDO
  END SUBROUTINE rttov_lower_case

  ELEMENTAL SUBROUTINE rttov_upper_case(ous, ins)
    ! convert a word to upper case
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(OUT) :: ous
    CHARACTER(LEN=*), INTENT(IN)  :: ins
    INTEGER :: i, ic, nlen
    nlen = LEN(ins)
    ous = ''
    DO i = 1, nlen
      ic = ICHAR(ins(i:i))
      IF (ic >= 97 .AND. ic < 122) THEN
        ous(i:i) = CHAR(ic-32)
      ELSE
        ous(i:i) = ins(i:i)
      ENDIF
    ENDDO
  END SUBROUTINE rttov_upper_case

  LOGICAL(KIND=jplm) FUNCTION rttov_isalpha(c)
    IMPLICIT NONE
    CHARACTER, INTENT(IN) :: c

    rttov_isalpha = ((c.GE.'a') .AND. (c.LE.'z')) &
               .OR. ((c.GE.'A') .AND. (c.LE.'Z'))
  END FUNCTION

  LOGICAL(KIND=jplm) FUNCTION rttov_isdigit(c)
    IMPLICIT NONE
    CHARACTER, INTENT(IN) :: c

    rttov_isdigit = (c.GE.'0') .AND. (c.LE.'9')
  END FUNCTION

  SUBROUTINE rttov_date_and_time(vl)
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(OUT) :: vl(8)

    INTEGER :: vlx(8)

    CALL DATE_AND_TIME(values = vlx)
    vl = vlx
  END SUBROUTINE

  SUBROUTINE rttov_cpu_time(t)
    IMPLICIT NONE
    REAL, INTENT(OUT) :: t
    CALL CPU_TIME(t)
  END SUBROUTINE

  SUBROUTINE rttov_countlines(nlines, f, err)
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(OUT) :: nlines
    CHARACTER(LEN=*),   INTENT(IN)  :: f
    INTEGER(KIND=jpim), INTENT(OUT) :: err
    CHARACTER(LEN=32) :: str

    nlines = 0
    OPEN(77, FILE=f, ERR=888)
    DO
      READ(77, *, ERR=888, END=777) str
      nlines = nlines + 1
    ENDDO
    777 CONTINUE
    CLOSE(77)

    RETURN
    888 CONTINUE
    err = 1_jpim
  END SUBROUTINE

  INTEGER(KIND=jpim) FUNCTION rttov_countwords(s)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: s
    INTEGER(KIND=jpim) :: n, i, l
    LOGICAL(KIND=jplm) :: in
    n = 0_jpim
    in = .FALSE.
    l = LEN(TRIM(s))
    DO i = 1, l
      IF (s(i:i) .EQ. ' ') THEN
        in = .FALSE.
      ELSEIF (.NOT. in) THEN
        n = n + 1
        in = .TRUE.
      ENDIF
    ENDDO
    rttov_countwords = n
  END FUNCTION

  SUBROUTINE rttov_banner(lun, text, err)
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(IN)  :: lun
    CHARACTER(LEN=*),   INTENT(IN)  :: text(:)
    INTEGER(KIND=jpim), INTENT(OUT) :: err

    INTEGER(KIND=jpim), PARAMETER :: xcol = 8_jpim
    CHARACTER(LEN=*),   PARAMETER :: cstar = '**********'
    INTEGER(KIND=jpim) :: ln, il, nl, ic, nc1, nc2, kc

    err = 0
    ln = LEN(text(1))
    nl = SIZE(text)

    DO ic = 1, xcol
      WRITE(lun, '(a)', ADVANCE='no', err=888) cstar
    ENDDO
    WRITE(lun, *, err=888)

    kc = xcol * 10 - 2 - ln

    IF (kc .LT. 0) THEN
      ln = xcol * 10 - 2
      kc = 0
    ENDIF

    nc1 = kc / 2
    nc2 = kc - nc1

    DO il = 1, nl + 2
      WRITE(lun, '(a)', ADVANCE='no', err=888) '*'
      IF ((il .EQ. 1) .OR. (il .EQ. nl + 2)) THEN
        DO ic = 1, xcol * 10 - 2
          WRITE(lun, '(" ")', ADVANCE='no', err=888)
        ENDDO
      ELSE
        DO ic = 1, nc1
          WRITE(lun, '(" ")', ADVANCE='no', err=888)
        ENDDO
        WRITE(lun, '(a)', ADVANCE='no', err=888) text(il-1)(1:ln)
        DO ic = 1, nc2
          WRITE(lun, '(" ")', ADVANCE='no', err=888)
        ENDDO
      ENDIF
      WRITE(lun, '(a)', ADVANCE='no', err=888) '*'
      WRITE(lun, *, err=888)
    ENDDO

    DO ic = 1, xcol
      WRITE(lun, '(a)', ADVANCE='no', err=888) cstar
    ENDDO
    WRITE(lun, *, err=888)

    RETURN
    888  CONTINUE
    err = 1_jpim
  END SUBROUTINE

  SUBROUTINE rttov_unlink(f, err)
    IMPLICIT NONE
    CHARACTER(LEN=*),   INTENT(IN)  :: f
    INTEGER(KIND=jpim), INTENT(OUT) :: err
    err = 0
    OPEN(77, FILE=f, IOSTAT=err)
    IF (err .NE. 0) RETURN
    CLOSE(77, STATUS='delete', IOSTAT=err)
  END SUBROUTINE

END MODULE
>>>>>>> mf-CY46T1_bf.02
