MODULE BATOR_RADAR_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

CONTAINS

!=====================================================================
! BATOR_FILTER_RADAR
! BATOR_RADAR_WIND_CLEANER
!=====================================================================

SUBROUTINE BATOR_FILTER_RADAR(cvar,ztent,ztwag,kbw,klw,i_elev,nb_elev,NLIN,NCOL)
!#############################################################
!
! Routine effectuant le filtrage median de la vitesse radiale Doppler
!
! NLIN,NCOL : nombre delignes et de colonnes du tableau (en general 512 x 512)
! DX,DY: demie-largeur de la fenetre de filtrage
!   (2*DX+1)*(2*DY+1) donne le nombre total maximal de points dans la fenetre de filtrage
! COEFMEDIAN=% du nomre de pixels non manquants necessaires pour
!   le calcul de la mediane
!
!  Th. Montmerle (CNRM/GMAP) : fevrier 2007

IMPLICIT NONE

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(IN) :: kbw,klw,i_elev,nb_elev
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
REAL(KIND=JPRB), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(NLIN*NCOL*kbw*nb_elev,klw)
CHARACTER(len=4), INTENT(IN)   :: cvar

REAL(KIND=JPRB), PARAMETER :: ZVRMAX=200.
INTEGER(KIND=JPIM), PARAMETER :: DX=2
INTEGER(KIND=JPIM), PARAMETER :: DY=2
INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=50
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB_FILTRE(:,:)
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB_LOC(:),PSORT_TAB_LOC(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
INTEGER(KIND=JPIM) ::  NELT,II,JJ,KI,KJ,KK,IMIN,IMAX,JMIN,JMAX
INTEGER(KIND=JPIM) ::  ICOUNT,iobs,iw,ioff, iret
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) '===>> MEDIAN FILTER'
WRITE(NULOUT,*) '  Variable traitee:',cvar
WRITE(NULOUT,*) '  Nb de pixels :',NLIN,'x',NCOL
! nombre d elements du sous-tableau:
NELT=(2*DX+1)*(2*DY+1)
WRITE(NULOUT,*) '  Filtre median applique a ',NELT,' pixels'

ALLOCATE(PTAB_FILTRE(NLIN,NCOL))
ALLOCATE(NBWAG(NLIN,NCOL))
NBWAG(:,:) = 0

select case (cvar)
case ('REFL')
  ioff=0
case ('DOPW')
  ioff=1
case default
  iret=1
end select

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF (ztwag(iw+ioff,4) /= RABSO) NBWAG(II,JJ)=1
      PTAB_FILTRE(II,JJ)=ztwag(iw+ioff,4)
   ENDDO
ENDDO

DO JJ=1,NLIN
   JMIN=JJ-DY
   JMAX=JJ+DY
   IF (JMIN < 1) JMIN=1
   IF (JMAX > NLIN) JMAX=NLIN
   DO II=1,NCOL
      IMIN=II-DX
      IMAX=II+DX
      IF (IMIN < 1) IMIN=1
      IF (IMAX > NCOL) IMAX=NCOL

      ICOUNT=0
      DO KI=IMIN,IMAX
        DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
          iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
          IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) ICOUNT=ICOUNT+1
        ENDDO
      ENDDO
      IF (FLOAT(ICOUNT)*100. > (NELT*COEFMEDIAN)) THEN
        ALLOCATE(PTAB_LOC(ICOUNT))
        ALLOCATE(PSORT_TAB_LOC(ICOUNT))
        KK=0
        DO KI=IMIN,IMAX
          DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
            iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
            IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) THEN
              KK=KK+1
              PTAB_LOC(KK) = ztwag(iw+ioff,4)
            ENDIF
          ENDDO
        ENDDO

        !* Classement des valeurs du tableau
        PSORT_TAB_LOC = PTAB_LOC
        DO KK=2,ICOUNT
          DO KI=1,KK-1
            IF (PSORT_TAB_LOC(KK) < PSORT_TAB_LOC(KI)) THEN
               DO KJ=KK-1,KI,-1
                 PSORT_TAB_LOC(KJ+1)=PSORT_TAB_LOC(KJ)
               ENDDO
               PSORT_TAB_LOC(KI)=PTAB_LOC(KK)
            ENDIF
          ENDDO
        ENDDO

        !* Median value
        PTAB_FILTRE(II,JJ) = PSORT_TAB_LOC(ICOUNT/2+1)
        DEALLOCATE(PTAB_LOC)
        DEALLOCATE(PSORT_TAB_LOC)
      ELSE
        PTAB_FILTRE(II,JJ) = RABSO
      ENDIF
   ENDDO
ENDDO

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF (PTAB_FILTRE(II,JJ) == RABSO) THEN
        IF (NBWAG(II,JJ) == 1) ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
      else
        if (NBWAG(II,JJ) == 0) ztent(iobs,NCINLV) = ztent(iobs,NCINLV) + 1
      ENDIF
      ztwag(iw+ioff,4) = PTAB_FILTRE(II,JJ)
   ENDDO
ENDDO

deallocate(NBWAG)

IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE BATOR_FILTER_RADAR

!=============================================================

SUBROUTINE BATOR_RADAR_WIND_CLEANER(cvar,ztent,ztwag,kbw,klw,i_elev,nb_elev,NLIN,NCOL,filter,EMPTY)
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

IMPLICIT NONE

! Declarations
!--------------
TYPE error
  REAL(KIND=JPRB)    :: ERR
  INTEGER(KIND=JPIM) :: IX, JY
END TYPE error

TYPE(error), ALLOCATABLE    :: LINE(:)
TYPE(error)                 :: TEMP

INTEGER(KIND=JPIM), INTENT(IN) :: kbw,klw,i_elev,nb_elev
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
REAL(KIND=JPRB), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(NLIN*NCOL*kbw*nb_elev,klw)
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
INTEGER(KIND=JPIM) ::  ptab_obs_init, ptab_obs_final
INTEGER(KIND=JPIM) ::  icount, iobs, iw, ioff
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',0,ZHOOK_HANDLE)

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
!w WRITE(NULOUT,*) '  Nb de wagons traites:',kw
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

IF (cvar /= 'DOPW') THEN
  WRITE(NULOUT,*)"BATOR_RADAR_WIND_CLEANER: BAD ARGUMENT!!"
  STOP
endif

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      if(ztwag(iw+1,4) /= RABSO) NBWAG(II,JJ)=1
      PTAB(II,JJ) = ztwag(iw+1,4)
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
             iobs = II + (JJ-1)*NCOL
             iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
             ztwag((iw+1),4) = RABSO 
             IF ( NBWAG(II,JJ) == 1) then
                ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
                icount = icount + 1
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
      iobs = II + (JJ-1)*NCOL
      iw = 2 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      ztwag((iw+1),4) = PTAB(II,JJ)
      IF (PTAB(II,JJ) == RABSO .AND. NBWAG(II,JJ) == 1) &  ! value changed to RABSO by cleaner
        &  ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
   ENDDO
  ENDDO

deallocate (NBWAG)
!wWRITE(NULOUT,*) '  kw0', kw0, ' iops0 ', iobs0
ENDIF

IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE BATOR_RADAR_WIND_CLEANER

END MODULE BATOR_RADAR_MOD
