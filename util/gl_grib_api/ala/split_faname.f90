SUBROUTINE split_faname(full_name,t)

  !
  ! Find grib parameters from a given FA-name
  !

  USE glkind, ONLY : jpim,jprb
  USE typez, ONLY : trans

  IMPLICIT NONE

  ! Input
  CHARACTER(LEN=*), INTENT( IN) :: full_name
  TYPE(trans)        , INTENT(OUT) :: t

  ! Local
  LOGICAL :: slev
  LOGICAL,external :: is_numeric

  !----------------------------------------------

  ! Set defaults
  t = trans('#','#','#',0,-1,-1,-1,'#',-1,'#','#')

  slev = .TRUE.

  SELECT CASE(full_name(1:1))

   CASE('P','H')
     IF ( is_numeric(full_name(2:6)) ) THEN
         READ(full_name(2:6),'(I5.5)')t%flev
         IF ( t%flev == 0 ) THEN
            t%flev = 100000
         ENDIF
         t%cpar = full_name(1:6)
         t%ctyp = full_name(7:)
         slev = .FALSE.
     ENDIF
   CASE('S')
     IF ( is_numeric(full_name(2:4)) ) THEN
        READ(full_name(2:4),'(I3.3)')t%flev
        t%cpar = full_name(1:4)
        t%ctyp = full_name(5:)
        slev = .FALSE.
     ENDIF
  END SELECT

  IF ( slev ) THEN
     t%cpar = full_name(1:4)
     t%ctyp = full_name(5:)
     t%flev = 0
  ENDIF

  RETURN

END SUBROUTINE split_faname

FUNCTION is_numeric(string)
  IMPLICIT NONE
  CHARACTER(len=*), INTENT(IN) :: string
  LOGICAL :: is_numeric
  REAL :: x
  INTEGER :: e
  READ(string,*,IOSTAT=e) x
  is_numeric = e == 0
END FUNCTION is_numeric
