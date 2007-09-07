!#############################################################
SUBROUTINE RADAR_WIND_CLEANER(cvar,kobs,kw,i_elev,nb_elev,NLIN,NCOL,filter,EMPTY)
!#############################################################
!
! Routine effectuant l'elimination des pixels mauvais 
! ou des elevations avec un probleme de CAF (Capture Automatique de Frequence`)
! pour la vitesse radiale.
!
! NLIN,NCOL : nombre delignes et de colonnes du tableau (en general 512 x 512)
! DX,DY: demie-largeur de la fenetre de filtrage: 
! DX=DY=2 pour le premier call (avant le filtre median)
! DX=DY=1 pour le deuxieme call (apres le filtre median)
!   (2*DX+1)*(2*DY+1) donne le nombre total maximal de points dans la fenetre de filtrage
! COEFMEDIAN= nombre minimum de pixels pour le calcul des moyennes (MEAN_ERR et MEAN_VAL)
!
!  C. Faccani (CNRM/GMAP) : Mars 2007
! -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

IMPLICIT NONE

! Declarations
!--------------
TYPE error
  REAL(KIND=JPRB)    :: ERR
  INTEGER(KIND=JPIM) :: IX, JY
END TYPE error

TYPE(error), ALLOCATABLE    :: LINE(:)
TYPE(error)                 :: TEMP

INTEGER(KIND=JPIM), INTENT(IN) :: kobs,kw,i_elev,nb_elev
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
INTEGER(KIND=JPIM)   :: DX, DY
CHARACTER(len=4), INTENT(IN)   :: cvar
LOGICAL :: filter        ! .TRUE. analyse des elevations  --> DX=DY=2, MEAN_VAL=5
                         ! .FALSE. elimination des pixels --> DX=DY=1, MEAN_VAL=10
LOGICAL   :: EMPTY         ! .TRUE. = doppler radar ---> radar wind available

INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=5
REAL(KIND=JPRB)   ,ALLOCATABLE  :: PTAB(:,:)
REAL(KIND=JPRB) ::  MEAN_ERR , MEAN_VAL, THRESHOLD
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
INTEGER(KIND=JPIM) ::  II,JJ,KI,KJ,KK
INTEGER(KIND=JPIM) ::  iobs0,kw0
INTEGER(KIND=JPIM) ::  ptab_obs_init, ptab_obs_final
INTEGER(KIND=JPIM) ::  icount
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('FILTER_RADAR',0,ZHOOK_HANDLE)

IF (filter) THEN
   WRITE(NULOUT,*)' '
   WRITE(NULOUT,*) '===>> FILTER CLEANER for elevation check'
   WRITE(NULOUT,*)' '
ELSE
   WRITE(NULOUT,*)' '
   WRITE(NULOUT,*) '===>> FILTER CLEANER for pixel check'
   WRITE(NULOUT,*)' '
ENDIF

WRITE(NULOUT,*) '  Variable traitee:',cvar
WRITE(NULOUT,*) '  Nb d elevations totales :',nb_elev,' Elevation #',i_elev
WRITE(NULOUT,*) '  Nb de wagons traites:',kw
WRITE(NULOUT,*) '  Nb de pixels :',NLIN,'x',NCOL
  !    write(NULOUT,*) "kobs:",kobs,"  kw:",kw

 IF (filter) THEN    ! check elevation
   DX = 2
   DY = 2
 ELSE                ! check pixel
   DX = 1
   DY = 1
 ENDIF

  ALLOCATE ( LINE((2*DX+1)*(2*DY+1)) )

WRITE(NULOUT,*) '  Filtre cleaner applique a ',(2*DX+1)*(2*DY+1),' pixels'

ALLOCATE(PTAB(NLIN,NCOL))
ALLOCATE(NBWAG(NLIN,NCOL))
NBWAG(:,:) = 0

 EMPTY = .FALSE.

  write(NULOUT,*)' Cleaner. NLIN,NCOL: ',NLIN,NCOL

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs0 = II + (JJ-1)*NCOL
      kw0 = 2 * ((i_elev-1) + nb_elev * (iobs0-1)) + 1
      IF (cvar == 'DOPW') THEN
        PTAB(II,JJ) = ZWAGON((kw0+kw+1),4)
      ELSE
        WRITE(NULOUT,*)"FILTER_RADAR: BAD ARGUMENT!!"
        STOP
      ENDIF
      IF (PTAB(II,JJ) /= RABSO) NBWAG(II,JJ)=1
   ENDDO
ENDDO

  IF (count(NBWAG==1) == 0 ) THEN    ! no radar wind available
    EMPTY = .TRUE.
    WRITE(NULOUT,*)' NO RADAR WIND'
    RETURN  
  ENDIF

  ptab_obs_init= count (abs(PTAB) <= 70._JPRB)
  write(NULOUT,*)' '
  write(NULOUT,*)'Begin of Cleaner. N of obs :', ptab_obs_init
  write(NULOUT,*)' '

DO JJ=1,NLIN
   DO II=1,NCOL

   KK = 0

! abs(70 m/s) is the maximum speed for French radars  
!---------------------------------------------- 

 if_value_exists :    IF (ABS(PTAB(II,JJ)) < 70.) THEN
 ! write(NULOUT, *)'Read:', PTAB(II,JJ)
 ! write(NULOUT, *)' '

     DO KI=-DX,DX
       DO KJ=-DY,DY

       IF ( KI == 0 .AND. KJ == 0.) CYCLE

          IF ( ( (II+KI) > 0 .AND. (II+KI) <= NCOL) .AND. &
               ( (JJ+KJ) > 0 .AND. (JJ+KJ) <= NLIN) )  THEN
             IF (ABS(PTAB(II+KI,JJ+KJ)) < 70.) THEN
               KK=KK+1
              LINE(KK)%ERR = PTAB(II,JJ) - PTAB(II+KI,JJ+KJ)
              LINE(KK)%IX  = II+KI
              LINE(KK)%JY  = JJ+KJ

 ! write(NULOUT, *)'Klapa', PTAB(II,JJ), PTAB(II+KI,JJ+KJ), &
 !   &        LINE(KK)%ERR, II,JJ,KI, KJ

             ENDIF
          ENDIF

       ENDDO
     ENDDO

   if_of_kk :  IF ( KK > 0 ) THEN

 ! order the errors from the smallest to the biggest 
 ! -------------------------------------------------
     DO KI= 1,KK-1
       DO KJ = KI+1, KK
        IF (  LINE(KI)%ERR > LINE(KJ)%ERR ) THEN
             TEMP = LINE(KI)
             LINE(KI)=LINE(KJ)
             LINE(KJ)= TEMP 
        ENDIF
       ENDDO
     ENDDO

 !   DO KI= 1,KK
 ! write(NULOUT, *)'ordered errors: ', LINE(KI), PTAB(LINE(KI)%IX,LINE(KI)%JY)
 !   ENDDO

     MEAN_ERR  = 0.
     MEAN_VAL = 0.
      if ( mod (KK, 2) == 0  .AND. KK >= (COEFMEDIAN - 1) ) then

          MEAN_ERR =( LINE(KK/2)%ERR + LINE(KK/2 +1)%ERR )/2.
          MEAN_VAL= (PTAB(LINE(KK/2)%IX,LINE(KK/2)%JY) + &
              &  PTAB(LINE(KK/2 +1)%IX,LINE(KK/2 +1)%JY) )/2.

      elseif ( (mod(KK, 2) /= 0) .AND. KK >= COEFMEDIAN ) then

         do KI = nint(float(KK)/2.) -1, nint(float(KK)/2.) +1

             MEAN_ERR = MEAN_ERR + LINE(KI)%ERR
             MEAN_VAL= MEAN_VAL + PTAB(LINE(KI)%IX,LINE(KI)%JY)

         enddo

         MEAN_ERR = MEAN_ERR /3.
         MEAN_VAL= MEAN_VAL /3.
      else  ! not enough obs
      !  write(NULOUT, *)' '
      !  write(NULOUT, '(a,x,I3,a)')' Not enough observations for the analysis (',KK,&
      !   '). Observation rejected'
      !  write(NULOUT, *)' '
         PTAB(II,JJ)  = RABSO  
         CYCLE
      endif

 ! write(NULOUT, *)' '
 ! write(NULOUT, *)' Error mean : ', MEAN_ERR, KK
 ! write(NULOUT, *)' Values mean: ', MEAN_VAL, KK
 ! write(NULOUT, *)' '

 ! check on PTAB(II,JJ): if PTAB(II,JJ) - MEAN_VAL is 
 ! too big, PTAB(II,JJ) is wrong! it must be rejected.
 ! -----------------------------------------------------------

    if (filter) then  
        THRESHOLD = 5.   ! elevation check 
    else               
        THRESHOLD = 10.  ! pixel check
    endif
       IF (ABS(PTAB(II,JJ) - MEAN_VAL) > THRESHOLD)  THEN
      !   write(NULOUT, *)' Difference with MEAN_VAL too big' 
      !   write(NULOUT, *) PTAB(II,JJ),'  Rejected'
      !   write(NULOUT, *)' '
           if (filter) then
                PTAB(II,JJ)  = RABSO   ! remove the obs if elevation check
           else
                PTAB(II,JJ)  = MEAN_VAL ! change the obs if pixel check
           endif
       ELSE

         DO KI= 1,KK
      !    write(NULOUT, *)' Diff: ', MEAN_ERR - LINE(KI)%ERR
           if ( abs(MEAN_ERR - LINE(KI)%ERR) > 10. ) THEN    ! error > 10 m/s --->
      !     write(NULOUT, *)'remove: ', PTAB(LINE(KI)%IX,LINE(KI)%JY)
            PTAB(LINE(KI)%IX,LINE(KI)%JY)=RABSO   ! valore eliminato
           endif
         ENDDO
      !  write(NULOUT, *) PTAB(II,JJ),' is good'
      !  write(NULOUT, *)' '
       ENDIF

   ELSE    ! if_of_kk
       
 !  KK=0 ---> no other observations around! this is noise
 ! ------------------------------------------------------

      !   write(NULOUT, *)' KK=0. No observations around'
      !   write(NULOUT, *) PTAB(II,JJ),' rejected '
      !   write(NULOUT, *)' '
          PTAB(II,JJ)  = RABSO
      
   ENDIF   if_of_kk

  !write(NULOUT, *)' '
   
   ENDIF if_value_exists
   ENDDO
ENDDO

 DEALLOCATE (LINE)

 ptab_obs_final =  count (abs(PTAB) <= 70.)

   write(NULOUT,*)'End of Cleaner. N of obs :', ptab_obs_final
   write(NULOUT,*)' '
   WRITE(NULOUT,'(F6.1,a)') float(ptab_obs_final)/float(ptab_obs_init)*100., &
   &                       '%  observations left'
!----------------------------------------------

IF ( filter ) THEN       ! elevation check

  if (float(ptab_obs_final)/float(ptab_obs_init) <= 0.15 ) then  !only 15% of obs saved. discard all

       WRITE(NULOUT,*)' '
       WRITE(NULOUT,*) ' !!!!!!  ELEVATION WRONG !!!!!!!   ----> all data rejected'
       WRITE(NULOUT,*)' '
       EMPTY= .TRUE.      ! don't use this observation

  icount =0
       DO JJ=1,NLIN
          DO II=1,NCOL
             iobs0 = II + (JJ-1)*NCOL
             kw0 = 2 * ((i_elev-1) + nb_elev * (iobs0-1)) + 1
             IF (cvar == 'DOPW') THEN
               ZWAGON((kw0+kw+1),4) = RABSO 
               IF ( NBWAG(II,JJ) == 1) then
                   ZENT(iobs0+kobs,NCINLV) = ZENT(iobs0+kobs,NCINLV) - 1
                  icount = icount + 1
               ENDIF
             ENDIF
          ENDDO
       ENDDO
       WRITE(NULOUT,*)' '
   write(NULOUT,*)' obs eliminate ', icount
       WRITE(NULOUT,*)' '
  endif
ELSE            ! pixel check
   
  DO JJ=1,NLIN
   DO II=1,NCOL
      iobs0 = II + (JJ-1)*NCOL
      kw0 = 2 * ((i_elev-1) + nb_elev * (iobs0-1)) + 1
      IF (cvar == 'DOPW') THEN
        ZWAGON((kw0+kw+1),4) = PTAB(II,JJ)
        IF (PTAB(II,JJ) == RABSO .AND. NBWAG(II,JJ) == 1) &  ! value changed to RABSO by cleaner
          &  ZENT(iobs0+kobs,NCINLV) = ZENT(iobs0+kobs,NCINLV) - 1
      ENDIF
   ENDDO
  ENDDO

WRITE(NULOUT,*) '  kw0', kw0, ' iops0 ', iobs0
ENDIF

IF (LHOOK) CALL DR_HOOK('FILTER_RADAR',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE RADAR_WIND_CLEANER
