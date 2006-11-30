MODULE fa_and_grib

 USE types

 IMPLICIT NONE

 INTEGER, PARAMETER :: maxtrans = 700

 TYPE(trans), SAVE :: trans_tab(maxtrans)

 LOGICAL :: set_trans_tab = .TRUE.

 CONTAINS

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE init_trans

  IMPLICIT NONE

#include "trans_tab.h"

  IF ( i > maxtrans ) THEN
     WRITE(6,*)'Increas maxtrans to ',i
     CALL abort
  ENDIF
  set_trans_tab = .FALSE.

  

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
  INTEGER :: trans_index(maxtrans)
  INTEGER :: trans_i_loc(1)
  INTEGER :: i

  !----------------------------------------------

  !
  ! Init table if not done
  !
  IF (set_trans_tab) CALL init_trans

  ! Set defaults
  t%lev = 1

  ! Search
  trans_i_loc = -1
  full_name_local = TRIM(full_name)
  DO i=1,2
  trans_index = 0
  WHERE(TRIM(full_name_local) == trans_tab%full_name) trans_index =  10

  trans_i_loc = MAXLOC(trans_index)

  IF ( trans_index(trans_i_loc(1)) /= 0 ) EXIT

  
  full_name_local(2:4) = 'NNN'

  ENDDO

  IF ( trans_index(trans_i_loc(1)) /= 0 ) THEN 
      t = trans_tab(trans_i_loc(1))
      t%full_name = full_name 
      IF ( full_name_local(2:4) == 'NNN' ) THEN
         READ(full_name(2:4),'(I3.3)')t%lev
         t%flev = t%lev
      ENDIF
  ELSE   
     WRITE(6,*)'Could not identify ',full_name
     WRITE(6,*)'Please add in inc/trans_tab.h'
     t = trans(TRIM(full_name),TRIM(full_name(1:8)),TRIM(full_name(9:)),0,0,00,00,000,'Unknown')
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

  TYPE(gribkey) :: k
  TYPE(trans)   :: t
  INTEGER       :: order
 
  ! Local

  INTEGER :: i,ii,istart,iend

  ! Init table if no done
  IF (set_trans_tab) CALL init_trans

  istart = 1
  iend   = SIZE(trans_tab)
  IF ( order == -1 ) THEN
  istart = SIZE(trans_tab)
  iend   = 1
  ENDIF
  
  
  !
  ! Spectral orography is treated special
  !
  ii = -1

  IF (k%ttt == 109 .OR. k%ttt == 100 ) THEN
     DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp .AND. &
            trans_tab(i)%typ == k%ttt ) THEN
            t = trans_tab(i)
            t%flev = k%lll
            t%lev  = k%lll
            WRITE(t%full_name(2:4),'(I3.3)')t%lev
            RETURN
        ENDIF
     ENDDO
  ELSEIF (k%ttt == 105 .AND. k%lll > 800 .AND. k%lll < 960) THEN
     DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp) THEN
            ii = i
            EXIT 
        ENDIF
     ENDDO
  ELSE
     DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp .AND. &
            trans_tab(i)%lev == k%lll .AND. &
            trans_tab(i)%typ == k%ttt) THEN
            ii = i
            EXIT 
        ENDIF
     ENDDO
  ENDIF

  IF (ii == -1 ) THEN
     t%par = ii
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

  TYPE(gribkey)    :: k
  CHARACTER(LEN=*) :: txt

  TYPE(trans)    :: t

  txt = ''
  CALL find_grb(k,t,1)
  IF ( t%par == -1 ) RETURN
  txt = t%txt

 END SUBROUTINE grib_text

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

END MODULE fa_and_grib
