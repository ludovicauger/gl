MODULE fa_and_grib

 !
 ! Handle translations between FA/LFI and GRIB
 !
 ! Ulf Andrae, SMHI, over many years
 !

 USE glkind, ONLY: jpim,jprb
 USE typez, ONLY : trans,gribkey,clen,full_name_len,nctrans
 USE namelist_control, ONLY : user_trans,maxekey

 IMPLICIT NONE

 CHARACTER(LEN=clen), PARAMETER :: &
                       dbz     = '(dBz)', &
                       sec     = '(s)', &
                       rad     = '(rad)', &
                       n_m_2   = '(N m-2)', &
                       m2_s_1  = '(m2 s-1)', &
                       m2_m_2  = '(m2 m-2)', &
                       pa_s_1  = '(Pa s-1)', &
                       m_s     = '(m s-1)', &
                       s_m     = '(s m-1)', &
                       temp    = '(K)'  , &
                       geop    = '(m2 s-2)', &
                       frac    = '(0-1)', &
                       water   = '(kg m-2)', &
                       pvu     = '(K m2 kg-1 s-1)', &
                       kg_kg_s_1 = '(kg kg-1 s-1)', &
                       kg_m_1_s_1 = '(kg m-1 s-1)', &
                       kg_kg_1 = '(kg kg-1)', &
                       j_kg_1  = '(J kg-1)', &
                       pers    = '(s-1)', &
                       dens    = '(kg m-3)', &
                       pres    = '(Pa)', &
                       pdep    = '(Pa)', &
                       hgt     = '(m)', &
                       effect  = '(W m-2)', &
                       energy  = '(J m-2)'

 INTEGER(KIND=jpim), PARAMETER :: maxtrans = 2000
 INTEGER(KIND=jpim)            :: numtrans = 0
 INTEGER(KIND=jpim)            :: numnctrans = 0


 TYPE(trans),   SAVE :: trans_tab(maxtrans)
 TYPE(nctrans), SAVE :: nc_tab(maxtrans)

 LOGICAL :: set_trans_tab = .TRUE.
 LOGICAL :: set_nctrans_tab = .TRUE.

 INTEGER(KIND=jpim) :: trans_printlev = 1

 CONTAINS

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE init_trans

  IMPLICIT NONE

  TYPE(trans) :: t

  INTEGER :: i,j,k

  !--------------------------------------------------------------

  !
  ! Empty field for unknown variables
  !
 
  i = 1
  trans_tab( i ) = trans('','','',0,0,0,0,0,0,'Unknown','') 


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
#include "trans_tab.h"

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
          trans_tab(i)=  trans('','','',0,0,0,0,0,0,'Unknown','Unknown')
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

 SUBROUTINE init_nctrans

  IMPLICIT NONE

  INTEGER :: i

  !--------------------------------------------------------------

  !
  ! Empty field for unknown variables
  !
 
  i = 1
  nc_tab( i ) = nctrans('#','#','#','#')

#include "nc_tab.h"

  IF ( i > maxtrans ) THEN
     WRITE(6,*)'Increase maxtrans to ',i
     CALL abort
  ENDIF

  numnctrans = i

  ! 
  ! Remove duplicated full names -> make sure
  ! user given translations are used
  ! 

  set_nctrans_tab  = .FALSE.

  RETURN

 END SUBROUTINE init_nctrans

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
  INTEGER(KIND=jpim) :: i,j,is

  LOGICAL :: issurfex

  !----------------------------------------------

  !
  ! Init table if not done
  !
  IF (set_trans_tab) CALL init_trans
  
  ! Set defaults
  t = trans('#','#','#',0,-1,-1,-1,-1,-1,'#','#')
  is = 1

  ! Search
  trans_i_loc = -1
  IF ( full_name(1:4) == 'SFX.' .or. & 
       full_name(1:4) == 'S1D_' .or. &
       full_name(1:4) == 'S01_' ) THEN
     issurfex = .TRUE.
     full_name_local = TRIM(full_name(5:))
  ELSEIF ( full_name(1:4) == 'X001' ) THEN
     issurfex = .TRUE.
     full_name_local = TRIM(full_name(5:))
  ELSEIF ( full_name(1:3) == 'X00' ) THEN
     issurfex = .TRUE.
     full_name_local = TRIM(full_name)
  ELSE
     issurfex = .FALSE.
     full_name_local = TRIM(full_name)
  ENDIF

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

      IF ( issurfex ) THEN
         t%cpar = full_name(1:4)
         t%ctyp = TRIM(full_name(5:))
         t%flev = 0
      ELSEIF ( full_name_local(2:6) == 'NNNNN' ) THEN
         READ(full_name(2:6),'(I5.5)')t%flev
         IF ( t%flev == 0 ) THEN
           t%flev = 100000
         ENDIF
         IF ( full_name_local(1:1) == 'H' ) THEN
           t%lev = t%flev
         ELSE
           t%lev = t%flev / 100
         ENDIF
      ELSEIF ( full_name_local(2:4) == 'NNN' ) THEN
         READ(full_name(2:4),'(I3.3)')t%flev
         IF ( t%typ == 117 ) is = 100
         t%lev = t%flev * is
      ENDIF

  ELSE   
     
     !
     ! No translation found, make a split with spaces in the second part
     !

     i=LEN(TRIM(full_name))
     DO j=i,1,-1
        IF ( full_name(j:j) == ' ' ) EXIT
     ENDDO

     !
     ! If no split done split in two even parts and make sure
     ! the first part is <= 8 and does not end with a space ...
     !

     IF ( j <= 1 ) j = i/2 

     DO WHILE ( j>8 .OR. full_name(j:j) == ' ' )
        j = j - 1
     ENDDO
     t = trans(TRIM(full_name),full_name(1:j-1),full_name(j:i),0,0,00,00,000,0,'Unknown','Unknown')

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
 ! In case of multi level fields (109,100) do
 ! no compare level
 !

  IF (  (k%ttt == 109 .OR.  k%ttt == 100) .AND. .NOT.              &
       ((k%ppp == 152 .AND. k%lll == 001  .AND. k%ggg == 128) .OR. &
        (k%ppp == 129 .AND. k%lll == 001  .AND. k%ggg == 128)) ) THEN

     DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp .AND. &
            trans_tab(i)%tri == k%tri .AND. &
            trans_tab(i)%typ == k%ttt ) THEN
            t = trans_tab(i)
            t%flev = k%lll
            t%lev  = k%lll
            SELECT CASE(k%ttt) 
             CASE(109)
              WRITE(t%full_name(2:4),'(I3.3)')t%lev
             CASE(100)
              SELECT CASE(t%lev) 
               CASE(:999)
                 WRITE(t%full_name(2:6),'(I3.3,I2.2)')t%lev,0
               CASE(1000:)
                 WRITE(t%full_name(2:6),'(I3.3,I2.2)')t%lev-1000,0
               CASE DEFAULT
                CALL ABORT
              END SELECT
             CASE DEFAULT
              CALL ABORT
            END SELECT
            RETURN
        ENDIF
     ENDDO
  ELSE
     DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp .AND. &
            trans_tab(i)%lev == k%lll .AND. &
            trans_tab(i)%tri == k%tri .AND. &
            trans_tab(i)%typ == k%ttt) THEN
            ii = i
            EXIT 
        ENDIF
     ENDDO
     IF (ii == -1 .AND. k%ttt == 105 ) THEN
      DO i=istart,iend,order
        IF (trans_tab(i)%tab == k%ggg .AND. &
            trans_tab(i)%par == k%ppp .AND. &
            trans_tab(i)%tri == k%tri .AND. &
            trans_tab(i)%typ == k%ttt ) THEN
            t = trans_tab(i)
            RETURN
        ENDIF
      ENDDO
     ENDIF
  ENDIF

  IF (ii == -1 ) THEN
     t%par       = ii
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

 SUBROUTINE grib_text(k,txt,unit)

  IMPLICIT NONE

  TYPE(gribkey)    :: k
  CHARACTER(LEN=*) :: txt,unit

  TYPE(trans)    :: t

  txt  = ''
  unit = ''
  IF ( k%name /='#' ) THEN
     CALL find_fa(k%name,t)
  ELSE
     CALL find_grb(k,t,1)
  ENDIF

  IF ( t%par == -1 ) RETURN

   txt = t%txt
  unit = t%unit

 END SUBROUTINE grib_text

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE print_trans_tab
  
  IMPLICIT NONE
  
  INTEGER(KIND=jpim) :: i

  IF (set_trans_tab) CALL init_trans

  DO i=2,numtrans
    
    WRITE(6,'(I4,1X,A,5(I5),1X,A,2X,A)')i,  &
               trans_tab(i)%full_name,  &
               trans_tab(i)%tab,        &
               trans_tab(i)%par,        &
               trans_tab(i)%lev,        &
               trans_tab(i)%typ,        &
               trans_tab(i)%tri,        &
          TRIM(trans_tab(i)%txt),       &
          TRIM(trans_tab(i)%unit)
  ENDDO

  RETURN
 END SUBROUTINE print_trans_tab

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE print_param_list
  
  IMPLICIT NONE
  
  INTEGER, PARAMETER :: param_id_max = 254
  INTEGER(KIND=jpim) :: i,j,k,ii,iis,tables(0:param_id_max)
  CHARACTER(LEN=10)  :: cmodel
  LOGICAL            :: lfirst,lfirst_tab

  IF (set_trans_tab) CALL init_trans

  iis = -1
  tables = -1
  DO i=1,numtrans
   IF ( TRIM(trans_tab(i)%full_name) == 'COVER001' ) iis = i
   tables(trans_tab(i)%tab) = 1
  ENDDO

  TABLES_LOOP : DO k=1,param_id_max

   lfirst_tab = .TRUE.
   IF ( tables(k) == -1 ) CYCLE

   DO j=1,1000

     ii=0
     cmodel = ' HARMONIE '
     lfirst = .TRUE.
     DO i=1,numtrans
      IF ( trans_tab(i)%par /= j ) CYCLE
      IF ( trans_tab(i)%tab /= k ) CYCLE
      ii = ii + 1

      IF ( lfirst ) THEN
        IF ( j <= param_id_max ) THEN

           IF ( lfirst_tab ) THEN
              WRITE(6,*)
              WRITE(6,*)
              WRITE(6,'(A,1X,I3.3)')'Table 2 version:',k
           ENDIF

           WRITE(6,*)
           WRITE(6,'(A,1X,I3.3)')'Parameter:',j
           WRITE(6,'(15X,A)')'FA/lfi name    Level   Type  Description'

           lfirst_tab = .FALSE.

        ENDIF
        IF ( j > param_id_max ) THEN
          WRITE(6,'(A,1X,I3.3)')'Parameter:',j
          WRITE(6,*)'ERROR: FORBIDDEN GRIB PARAMETER'
        ENDIF
        lfirst = .FALSE.
      ENDIF

      IF ( i >= iis ) cmodel = ' SURFEX'
      WRITE(6,'(I4,A10,1X,A20,3X,I5,3X,I3,3X,A,2X,A)') &
                 ii,cmodel,               &
                 trans_tab(i)%full_name,  &
                 trans_tab(i)%lev,        &
                 trans_tab(i)%typ,        &
            TRIM(trans_tab(i)%txt),       &
            TRIM(trans_tab(i)%unit)
     ENDDO

   ENDDO

 ENDDO TABLES_LOOP

  RETURN
 END SUBROUTINE print_param_list

! --------------------------------------------------------------
! --------------------------------------------------------------
! --------------------------------------------------------------

 SUBROUTINE find_nc(full_name,t)

  !
  ! Find netcdf parameters from a given FA-name
  !

  ! Input
  CHARACTER(LEN=clen), INTENT( IN) :: full_name
  TYPE(nctrans)      , INTENT(OUT) :: t

  ! Local
  CHARACTER(LEN=full_name_len) :: full_name_local
  INTEGER(KIND=jpim) :: trans_index(maxtrans)
  INTEGER(KIND=jpim) :: trans_i_loc(1)
  INTEGER(KIND=jpim) :: i

  LOGICAL :: issurfex

  !----------------------------------------------

  !
  ! Init table if not done
  !
  IF (set_nctrans_tab) CALL init_nctrans
  
  ! Set defaults
  t = nctrans('#','#','#','#','#','#')

  ! Search
  trans_i_loc = -1
  IF ( full_name(1:4) == 'SFX.' .or. & 
       full_name(1:2) == 'X0' ) THEN
     issurfex = .TRUE.
     full_name_local = TRIM(full_name(5:))
  ELSE
     full_name_local = TRIM(full_name)
     issurfex = .FALSE.
  ENDIF

  DO i=1,2

     trans_index = 0
     WHERE(TRIM(full_name_local) == nc_tab%full_name) trans_index =  10

     trans_i_loc = MAXLOC(trans_index)

     IF ( trans_index(trans_i_loc(1)) /= 0 ) EXIT

     IF ( .NOT. issurfex ) THEN
        SELECT CASE(full_name_local(1:1))
        CASE('P','H')
           full_name_local(2:6) = 'NNNNN'
        CASE DEFAULT
           full_name_local(2:4) = 'NNN'
        END SELECT
     !ELSE
     !   ! SURFEX patch fields
     !   IF ( t%lev_type == 'X') THEN
     !       IF LISDIGIT(full_name_local(3:3)) THEN
     !           full_name_local(3:3) = 'X'
     !       IF LISDIGIT(full_name_local(4:4)) THEN 
     !           full_name_local(4:4) = 'X'
     !       IF LISDIGIT(full_name_local(5:5)) THEN
     !           full_name_local(5:5) = 'X'
     !       IF LISDIGIT(full_name_local(6:6)) THEN 
     !           full_name_local(6:6) = 'X'
     !   ENDIF
     ENDIF
  ENDDO

  IF ( trans_index(trans_i_loc(1)) /= 0 ) THEN 

      t = nc_tab(trans_i_loc(1))
      t%full_name = full_name

  ENDIF

  RETURN

 END SUBROUTINE find_nc


END MODULE fa_and_grib
