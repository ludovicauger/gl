!     ######spl
      SUBROUTINE WRITE_SURFX2_ARO(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX2 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!      original                                                     01/08/03
!!      A.Alias  06/2007 Write a 2D field from a GAUSSian Grid
!!      A.Alias  12/2008 Write a 2D field in a FA file
!!      P.Marguinaud 08/2010 Cleaning
!!      B.Decharme 02/2009 Update unpacking routine
!!      A.Alias  06/2010 Write a 2D field in a FA file modified for ALADIN
!!      P.Marguinaud 07/2011 use YSURFEX_CACHE_OUT + cleaning
!!      P.Marguinaud 09/2012 Remove unused case; assume HDIR is always 'H'
!!      P.Marguinaud 10/2014 Store masks
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE , NLUOUT, NMASK, CMODE, CMASK,            &
                           & NGPTOTG,                                                 &
                           & NI, NJ, NEXTI, NEXTJ, NCOUNT_TAG, NGPTOT, MYPROC, NPROC, &
                           & NGPTOTLS, NGPTOTMX, NPRCIDS, NTAG, CFILETYPE,            &
                           & NPROMA, NINDX1, NINDX2, NKPROMA,                         &
                           & LWRITE, XGPGW, NCOUNTW, LCOUNTW, NCOUNTW_TOT,            &
                           & NGPTOT_CAP, LGAUSS, SURFEX_FIELD_BUF_EXIST,              &
                           & SURFEX_FIELD_BUF_ADD, SURFEX_FIELD_BUF_GET, LFMWRIT,     &
                           & YSURFEX_CACHE_OUT, LLMSESAVE, SURFEX_FIELD_X
!
!
USE MODI_UNPACK_1D_1D

USE MODE_WRITE_SURF_FA

!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN)  :: KL1      ! number of points
INTEGER,                  INTENT(IN)  :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),         INTENT(IN)  :: HDIR     ! type of field :
!                                                 ! 'H' : field with
!                                                 !       horizontal spatial dim.
!                                                 ! '-' : no horizontal dim.
!
!
!*      0.2   Declarations of local variables
!
INTEGER           :: J1, JI, JJ, JP, IGPTOT
!
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZGPG   ! work array read in the file
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZGPGFA ! work array read in the file
REAL, DIMENSION(:),     ALLOCATABLE :: ZGPTOT ! work array read in the file
REAL, DIMENSION(:),     ALLOCATABLE :: ZGPTOTMX! work array read in the file
TYPE (SURFEX_FIELD_X), POINTER :: YLPFIELD (:)
LOGICAL :: LLSAVE
!-------------------------------------------------------------------------------
!
!*      1.    Case of an horizontal field usually distributed on several proc
!             ---------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_ARO',0,ZHOOK_HANDLE)

KRESP = 0

YLPFIELD => NULL ()

!
IF (.NOT. LFMWRIT) THEN
  IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,HREC)) THEN
    CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,PFIELD,HREC,CMASK,KD1=NGPTOT,KD2=KL2)
  ENDIF
  CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_OUT,YLPFIELD,HREC)
ENDIF
IF (LCOUNTW) THEN
  NCOUNTW_TOT= NCOUNTW_TOT + KL2
  GOTO 999
END IF

ALLOCATE(ZGPTOTMX(NKPROMA))

LLSAVE =  ASSOCIATED (YLPFIELD) .AND. (.NOT. LFMWRIT) .AND. LLMSESAVE (HREC)
DO JP=1,KL2
!
!*      1.1   Unpack field for current Nproma loop 
!             ------------------------------------
!
  ZGPTOTMX=0.
!unmask du tableau de taille du mask vers un tableau de taille FULL
  CALL UNPACK_1D_1D(NMASK,PFIELD(:,JP),ZGPTOTMX)
!
!*      1.2   Stores the field in buffer
!             --------------------------
!
  IF (LFMWRIT) THEN
    NCOUNTW=NCOUNTW+1
    XGPGW(NINDX1:NINDX2,NCOUNTW)=ZGPTOTMX
  ELSE IF (LLSAVE) THEN
    YLPFIELD (JP)%P (NINDX1:NINDX2) = ZGPTOTMX
  ENDIF
!
END DO
!
DEALLOCATE(ZGPTOTMX)
!
!-------------------------------------------------------------------------------
IF ((.NOT. LWRITE) .OR. (.NOT. LFMWRIT)) GOTO 999
!-------------------------------------------------------------------------------
!
!*      1.3   At end of nproma loop, recovers the entire field
!             ------------------------------------------------
!
!ZGPTOT est un tableau de taille NGPTOT qui contient la zone
!du champ total aladin associé au proc courant (et non masqué)
ALLOCATE(ZGPTOT(NGPTOT))
ZGPTOT = 0.
IF(LGAUSS) THEN
!     dimension du tableau 1D de la grille de GAUSS
  IGPTOT=NGPTOTG
ELSE
!     dimension du tableau 1D Aladin total (C+I+E)
  IGPTOT=(NI+NEXTI)*(NJ+NEXTJ)
ENDIF
!   Tableau contenant tout le domaine Aladin/Arpege 
ALLOCATE(ZGPG(IGPTOT,KL2))
ZGPG=0.

DO JP=1,KL2
  ZGPTOT(1:NGPTOT_CAP) = XGPGW(1:NGPTOT_CAP,(JP-KL2)+NCOUNTW)

  NCOUNT_TAG=NCOUNT_TAG+1
  CALL AROWRGP_SURF2(CMODE,NGPTOT,ZGPTOT,IGPTOT,ZGPG(:,JP), &
                   & NCOUNT_TAG,MYPROC,1,NPROC,NPRCIDS,NTAG, &
                   & NGPTOTLS,NGPTOTMX,NLUOUT)
END DO
!
!-------------------------------------------------------------------------------
! Next is only for writing processor
!-------------------------------------------------------------------------------
!
IF (MYPROC==1) THEN
  IF(CFILETYPE=='FA') THEN
    IGPTOT=(MAX(NGPTOTG,NI*NJ))
    ALLOCATE(ZGPGFA(IGPTOT,KL2))
    IF(LGAUSS) THEN
      ZGPGFA(:,:)=ZGPG(:,:)
    ELSE
!        Remove E Aladin zone
      J1=0
      DO JJ=1,NJ
        DO JI=1,NI
          ZGPGFA(JI+(NI*(JJ-1)),:)=ZGPG(J1+JI+(NI*(JJ-1)),:)
        END DO
        J1=J1+NEXTI
      END DO
    ENDIF
    CALL WRITE_SURFN_FA(HREC,IGPTOT,KL2,ZGPGFA,KRESP,HCOMMENT,HDIR)
    CALL ERROR_READ(NLUOUT,HREC,KRESP)
    DEALLOCATE(ZGPGFA)

  ELSE

!*      1.5   2D field (ALADIN)
!             -------------------------------------------
!*   Keeps only physical points (removes zone E)
!
!     transvasement de la zone C+I du grand tableau Aladin dans 
!     la partie physique des champs MNH (partie hors points de garde)
    ALLOCATE(ZWORK(NI,NJ,KL2))
    DO JJ=1,NJ
      DO JI=1,NI
        ZWORK(JI,JJ,:) = ZGPG((JJ-1)*(NI+NEXTI)+JI,:)
      END DO
    END DO
!
!*   Writes the entire field
!
    CALL WRITE_IN_LFI_X3(HREC,NI,NJ,KL2,ZWORK,KRESP,HCOMMENT)
    CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
    DEALLOCATE(ZWORK)

  ENDIF
! 
END IF
DEALLOCATE(ZGPG)
DEALLOCATE(ZGPTOT)
!
!-------------------------------------------------------------------------------
999 CONTINUE

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFX2_ARO
