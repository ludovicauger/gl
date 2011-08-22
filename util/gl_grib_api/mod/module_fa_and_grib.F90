MODULE fa_and_grib

 USE glkind, ONLY: jpim,jprb
 USE typez, ONLY : trans,grib_api_key,clen,full_name_len
 USE namelist_control, ONLY : user_trans,maxekey

 IMPLICIT NONE

 INTEGER(KIND=jpim), PARAMETER :: maxtrans = 1000
 INTEGER(KIND=jpim)            :: numtrans = 0

 TYPE(trans), SAVE :: trans_tab(maxtrans)

 LOGICAL :: set_trans_tab = .TRUE.

 INTEGER(KIND=jpim) :: trans_printlev = 1

 CONTAINS

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE init_trans

  IMPLICIT NONE

  !TYPE(trans) :: t

  INTEGER :: i,j,k

  !--------------------------------------------------------------

  !
  ! Empty field for unknown variables
  !
 
  i = 1
! trans_tab( i ) = trans('','','',0,0,0,0,0,'Unknown') 


  !
  ! Add translations given by user
  !

  DO j=1,maxekey
    IF ( TRIM(user_trans(j)%full_name) == '#' ) EXIT
    i = i + 1
    trans_tab(i) = user_trans(j)
    IF (TRIM(user_trans(j)%cpar) == '#' .OR. &
        TRIM(user_trans(j)%ctyp) == '#' )  THEN
        trans_tab(i)%cpar = trans_tab(i)%full_name(1:4)
        trans_tab(i)%ctyp = trans_tab(i)%full_name(5:)
    ENDIF
  ENDDO

  k = i

!#include "trans_tab.h"

  IF ( i > maxtrans ) THEN
     WRITE(6,*)'Increase maxtrans to ',i
     CALL abort
  ENDIF

  numtrans = i


  ! 
  ! Remove duplicated full names -> make sure
  ! user given translations are used
  ! 

  DO j=1,k-1
    DO i=k+1,numtrans
       IF ( TRIM(user_trans(j)%full_name) ==  &
            TRIM( trans_tab(i)%full_name) ) THEN
          !trans_tab(i)=  trans('','','',0,0,0,0,0,'Unknown')
          WRITE(6,*)'REMOVE',i,j,TRIM(user_trans(j)%full_name)
       ENDIF
    ENDDO
  ENDDO
  
  set_trans_tab  = .FALSE.

  RETURN

 END SUBROUTINE init_trans

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE find_fa(full_name,t)

  !
  ! Find grib parameters from a given FA-name
  !

  ! Input
  CHARACTER(LEN=clen), INTENT( IN) :: full_name
  TYPE(trans)        , INTENT(OUT) :: t

  ! Local
  CHARACTER(LEN=full_name_len) :: full_name_local
  INTEGER(KIND=jpim) :: trans_index(maxtrans)
  INTEGER(KIND=jpim) :: trans_i_loc(1)
  INTEGER(KIND=jpim) :: i,j

  !----------------------------------------------

  !
  ! Init table if not done
  !
  IF (set_trans_tab) CALL init_trans
  
  ! Set defaults
  ! t = trans('#','#','#',0,-1,-1,-1,-1,'#')

  ! Search
  trans_i_loc = -1
  full_name_local = TRIM(full_name)


  DO i=1,2

     trans_index = 0
     WHERE(TRIM(full_name_local) == trans_tab%full_name) trans_index =  10

     trans_i_loc = MAXLOC(trans_index)

     IF ( trans_index(trans_i_loc(1)) /= 0 ) EXIT

     SELECT CASE(full_name_local(1:1))
     CASE('P','H')
        full_name_local(2:6) = 'NNNNN'
     CASE DEFAULT
        full_name_local(2:4) = 'NNN'
     END SELECT

  ENDDO


  IF ( trans_index(trans_i_loc(1)) /= 0 ) THEN 

      t = trans_tab(trans_i_loc(1))
      t%full_name = full_name 

      IF ( full_name_local(2:6) == 'NNNNN' ) THEN
         READ(full_name(2:6),'(I5.5)')t%flev
         IF ( t%flev == 0 ) THEN
           t%flev = 100000._jprb
         ENDIF
         IF ( full_name_local(1:1) == 'H' ) THEN
           t%level = t%flev
         ELSE
           t%level = t%flev / 100._jprb
         ENDIF
      ELSEIF ( full_name_local(2:4) == 'NNN' ) THEN
         READ(full_name(2:4),'(I3.3)')t%flev
         t%level = t%flev
      ENDIF

  ELSE   
     IF ( trans_printlev > 0 ) THEN
        WRITE(6,*)'Could not identify ',full_name
     ENDIF
     
     ! Handle short names like the ones from a PGD.fa file
     i=LEN(TRIM(full_name))
     IF ( i <= 8 ) THEN
        j = i/2
        !t = trans(TRIM(full_name),TRIM(full_name(1:j)),TRIM(full_name(j+1:i)),0,0,00,00,000,'Unknown')
     ELSE
        !t = trans(TRIM(full_name),TRIM(full_name(1:8)),TRIM(full_name(9:)),0,0,00,00,000,'Unknown')
     ENDIF
  ENDIF

  RETURN

 END SUBROUTINE find_fa

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE find_grb(k,t,order)

  !
  ! Find lfi or fa names from a given combination of
  ! gribparameters
  ! if order ==  1 search forward  (  fa-files )
  ! if order == -1 search backward ( lfi-files )
  !

  IMPLICIT NONE

  ! Input

  TYPE(grib_api_key) :: k
  TYPE(trans)   :: t
  INTEGER(KIND=jpim)       :: order
 
  ! Local

  INTEGER(KIND=jpim) :: i,ii,istart,iend

  ! Init table if not already done
  IF (set_trans_tab) CALL init_trans

  IF ( order == 1 ) THEN
     istart = 1
     iend   = SIZE(trans_tab)
  ELSE
     istart = SIZE(trans_tab)
     iend   = 1
  ENDIF
  
  ii = -1

 !
 ! Find matching table,par,typ,lev in trans_tab.
 ! In case of multi level fields ('hybrid',100) do
 ! no compare level
 !

  IF (  (k%levtype == 'hybrid' .OR.  k%levtype == 'Pressure' ) .AND. .NOT.              &
       ((k%shortname == 'lnps' .AND. k%level == 001  .AND. k%t2v == 128) .OR. &
        (k%shortname == 'z'    .AND. k%level == 001  .AND. k%t2v == 128)) ) THEN

     DO i=istart,iend,order
        IF (trans_tab(i)%t2v == k%t2v .AND. &
            trans_tab(i)%shortname == k%shortname .AND. &
            trans_tab(i)%levtype == k%levtype ) THEN
            t = trans_tab(i)
            t%flev = k%level
            t%level  = k%level
            WRITE(t%full_name(2:4),'(I3.3)')t%level
            RETURN
        ENDIF
     ENDDO
  ELSE
     DO i=istart,iend,order
        IF (trans_tab(i)%t2v == k%t2v .AND. &
            trans_tab(i)%shortname == k%shortname .AND. &
            trans_tab(i)%level == k%level .AND. &
            trans_tab(i)%levtype == k%levtype) THEN
            ii = i
            EXIT 
        ENDIF
     ENDDO
  ENDIF

  IF (ii == -1 ) THEN
     t%shortname       = '#'
     t%full_name = 'not_found'
     t%cpar      = 'not_found'
     t%ctyp      = 'not_found'
     RETURN
  ENDIF

  t = trans_tab(ii)

  RETURN

 END SUBROUTINE find_grb

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE grib_text(k,txt)

  IMPLICIT NONE

  TYPE(grib_api_key)    :: k
  CHARACTER(LEN=*) :: txt

  TYPE(trans)    :: t

  txt = ''
  IF ( k%faname /='#' ) THEN
     CALL find_fa(k%faname,t)
  ELSE
     CALL find_grb(k,t,1)
  ENDIF

  IF ( t%shortname == '#' ) RETURN

  txt = t%txt

 END SUBROUTINE grib_text

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE print_trans_tab
  
  IMPLICIT NONE
  
  INTEGER(KIND=jpim) :: i

  IF (set_trans_tab) CALL init_trans

  IF (.FALSE.) THEN
  DO i=1,numtrans
    WRITE(6,'(3A,4(I3.3,A),A)') '#',TRIM(trans_tab(i)%full_name),  &
           '#',trans_tab(i)%t2v,        &
           '#',trans_tab(i)%shortname,        &
           '#',trans_tab(i)%level,        &
           '#',trans_tab(i)%levtype,        &
           '#',TRIM(trans_tab(i)%txt)
  ENDDO

  RETURN
  ENDIF

  DO i=1,numtrans
    WRITE(6,'(I4,1X,A,4(I5),1X,A)')i,     &
               trans_tab(i)%full_name,  &
               trans_tab(i)%t2v,        &
               trans_tab(i)%shortname,        &
               trans_tab(i)%level,        &
               trans_tab(i)%levtype,        &
          TRIM(trans_tab(i)%txt)
  ENDDO

  RETURN
 END SUBROUTINE print_trans_tab

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

END MODULE fa_and_grib
