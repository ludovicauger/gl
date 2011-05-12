!     ######spl
      SUBROUTINE READ_SURFX1_ARO(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!        modularization in order to add the NPROMA loop (V. Masson) dec 2005
!!        Jun 2007 Reading a field from a GAUSSian Grid (ARPEGE field) - EAC A.Alias
!!        May 2008 Reading from a FA file for ARPEGE - A.Alias
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE , NLUOUT,  NMASK,          &
                             CMODE,                                 &
                             NGPTOTG,                               &
                             NI, NJ, NMASDEV,                       &
                             NEXTI, NEXTJ, NGPTOT, NOFFSET, CFILETYPE,&
                             NBLOCK, NPROMA, NINDX1, NINDX2, NKPROMA, &
                             NCOUNTR, NCOUNTR_TOT, XGPGR, LCOUNTR,    &
                             LREAD, NGPTOT_CAP, CMASK, LWRITE
!
USE MODI_PACK_1D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN) :: KL       !  number of points
REAL, DIMENSION(KL), INTENT(OUT):: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(OUT):: HCOMMENT ! comment
CHARACTER(LEN=1),        INTENT(IN)  :: HDIR     ! type of field :
!                                                ! 'H' : field with
!                                                !       horizontal spatial dim.
!                                                ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string
INTEGER           :: JI, JJ, IGPTOT

REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORKALD_FULL! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZGPTOT  ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZGPTOTMX! work array read in the file
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',0,ZHOOK_HANDLE)
KRESP = 0
PFIELD = 0.
!
IF (NBLOCK==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!*      1.    Case of an horizontal field usually distributed on several proc
!             ---------------------------------------------------------------
!
IF (HDIR=='H') THEN
!
! Reading of a 2D fields, masked and packed into 1D vector 
!
  IF (LCOUNTR) NCOUNTR_TOT = NCOUNTR_TOT+1
!
!----------------------------------------------------------------------------
  IF (LREAD) THEN
!----------------------------------------------------------------------------

   IF (CFILETYPE=='FA') THEN
!
!*      1.1.1   Reading of the physical part of the field in the file 
!               -----------------------------------------------------
!* Reading of any 1D field in GAUSSian GRID
!
!  tableau contenant tout le domaine ARPEGE
     IGPTOT=NGPTOTG
     ALLOCATE(ZWORKALD_FULL(IGPTOT))
     CALL READ_SURFX1_FA(HREC,IGPTOT,ZWORKALD_FULL(:),KRESP,HCOMMENT,HDIR)
     CALL ERROR_READ(NLUOUT,HREC,KRESP)

   ELSE

!
!*      1.1.2   Reading of the physical part of the field in the file
!               -----------------------------------------------------
!* Reading 2D field (ALADIN ...)
!
     ALLOCATE(ZWORK(NI,NJ))
     CALL READ_IN_LFI_X2(HREC,NI,NJ,ZWORK,KRESP,HCOMMENT)
!
!
!* Adds E Aladin zone
!  ------------------
!
!dimension du tableau 1D Aladin total (C+I+E)
     IGPTOT=(NI+NEXTI)*(NJ+NEXTJ)
!tableau contenant tout le domaine Aladin
     ALLOCATE(ZWORKALD_FULL(IGPTOT))
     ZWORKALD_FULL=0.
!transvasement de la partie physique des champs MNH (partie hors points de
!garde) dans la zone C+I du grand tableau Aladin
     DO JJ=1,NJ
       DO JI=1,NI
         ZWORKALD_FULL((JJ-1)*(NI+NEXTI)+JI) = ZWORK(JI,JJ)
       END DO
     END DO
     DEALLOCATE(ZWORK)

   ENDIF
!
!*      1.2   Distribution of each processor of its part of field
!             ---------------------------------------------------
!
!decoupage par proc
!ZGPTOT est un tableau de taille NGPTOT qui contient la zone
!du champ total aladin associé au proc courant
   ALLOCATE(ZGPTOT(NGPTOT))
   ZGPTOT=0.
   CALL ARORDGP_SURF(CMODE,IGPTOT,ZWORKALD_FULL,NGPTOT,ZGPTOT,NOFFSET,NLUOUT)
   DEALLOCATE(ZWORKALD_FULL)
!
!
!*      1.3   Stores field in buffer in order to avoid further reading
!             --------------------------------------------------------
!
! This is done when counting is finished, so that buffer is allocated.
!
   IF (.NOT. LCOUNTR) THEN
     NCOUNTR = NCOUNTR + 1
     XGPGR(1:NGPTOT_CAP,NCOUNTR) = ZGPTOT(1:NGPTOT_CAP)
   END IF
!----------------------------------------------------------------------------
  ELSE
!----------------------------------------------------------------------------
!
!*      2.    Recovers field from buffer
!             --------------------------
!
   ALLOCATE(ZGPTOT(NGPTOT))
   NCOUNTR = NCOUNTR + 1
   ZGPTOT = 0.
   ZGPTOT(1:NGPTOT_CAP) = XGPGR(1:NGPTOT_CAP,NCOUNTR)  
!
!----------------------------------------------------------------------------
  END IF
!----------------------------------------------------------------------------
!
!*      3.    NPROMA loop on each processor
!             -----------------------------
!
!decoupage par bloc de NPROMA
!ZGPTOTMX est un tableau de taille NGPTOTMX qui contient la zone
!du champ du bloc NPROMA associee au proc courant
  ALLOCATE(ZGPTOTMX(NKPROMA))
  ZGPTOTMX=0.
  ZGPTOTMX=ZGPTOT(NINDX1:NINDX2)
!
!
!*      4.    Packing of the field in a vector for the surface
!             ------------------------------------------------
!
!mask du tableau de taille FULL en fonction du type de surface
  CALL PACK_1D_1D(NMASK,ZGPTOTMX,PFIELD)

!
  DEALLOCATE(ZGPTOT)
  DEALLOCATE(ZGPTOTMX)
!
!-------------------------------------------------------------------------------
ELSEIF (HDIR=='A') THEN
!-------------------------------------------------------------------------------
!
!*      5.    Reading of a complete horizontal field
!             --------------------------------------
!
!
  IF (.NOT. LREAD .AND. .NOT. LWRITE) THEN
    PFIELD = 0.
    IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',1,ZHOOK_HANDLE)
    RETURN
  END IF
!
!* In this case, the entire field is read, there is no splitting distribution on 
!  processors and no splitting on the NPROMA blocks.
!
  ALLOCATE(ZWORK(NI,NJ))
  IF (CFILETYPE=='LFI') THEN
    CALL READ_IN_LFI_X2(HREC,NI,NJ,ZWORK,KRESP,HCOMMENT)
  ELSEIF (CFILETYPE=='FA') THEN
    print*, 'read_surfx1_aro : HDIR=A ajouter la routine pour lire un champ 2D dans un FA HREC=',HREC
    STOP
  END IF
  !
  DO JJ=1,NJ
    DO JI=1,NI
      PFIELD((JJ-1)*(NI+NEXTI)+JI) = ZWORK(JI,JJ)
    END DO
  END DO
  DEALLOCATE(ZWORK)
!
!-------------------------------------------------------------------------------
ELSE
!-------------------------------------------------------------------------------
!
!*      6.    Reading of any 1D field
!             -----------------------
!
!
! Reading of any 1D field
!
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,SIZE(PFIELD),PFIELD(:),IGRID,ILENCH,HCOMMENT,KRESP)
    CALL ERROR_READ(NLUOUT,HREC,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    print*, 'read_surfx1_aro : HDIR=autre ajouter la routine pour lire un champ 1D dans un FA HREC=',HREC
      STOP
  END IF
!
ENDIF
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX1_ARO
