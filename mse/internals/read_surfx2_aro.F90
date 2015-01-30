!     ######spl
      SUBROUTINE READ_SURFX2_ARO(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX2 is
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
!!        Jun 2007 Reading a field from a GAUSSian Grid (ARPEGE field) - EAC A.Alias
!!        Jul 2010 Read only for NBLOCK==1 and distribute on other procs
!!                                                     P.Marguinaud
!!        Dec 2010 Update packing routine - B. Decharme
!!        Dec 2010  Change for ALADIN (FA file) - A.Alias
!!        Jul 2011 Use YSURFEX_CACHE_IN + cleaning (P.Marguinaud)
!!        Sep 2012 Remove unused case; assume HDIR is always 'H' (P.Marguinaud)
!!        Oct 2014 Dummy cache case; P.Marguinaud
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE , NLUOUT,  NMASK,  &
                           & CMODE, CMASK,                  &
                           & NGPTOTG,                       &
                           & NI, NJ, MYPROC,                &
                           & NEXTI, NEXTJ, NGPTOT, NOFFSET, &
                           & CFILETYPE,                     &
                           & NBLOCK, NPROMA, NINDX1, NINDX2,&
                           & LWRITE, LREAD,LGAUSS,          &
                           & NKPROMA,                       &
                           & SURFEX_FIELD_BUF_ADD,          &
                           & SURFEX_FIELD_BUF_GET,          &
                           & SURFEX_MPI_TAG,                &
                           & SURFEX_FIELD_BUF_EXIST,        &
                           & YSURFEX_CACHE_IN,              &
                           & SURFEX_FIELD_X,                &
                           & LFMREAD
!
!
USE MODI_PACK_1D_1D

USE MODE_READ_SURF_FA
USE YOMLUN, ONLY : NULOUT
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                 INTENT(IN)  :: KL1      ! number of points
INTEGER,                 INTENT(IN)  :: KL2      ! second dimension
REAL, DIMENSION(KL1,KL2),INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,                 INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),      INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),        INTENT(IN)  :: HDIR     ! type of field :
!                                                ! 'H' : field with
!                                                !       horizontal spatial dim.
!                                                ! '-' : no horizontal dim.

#include "arordgp_surf2.intfb.h"

!
!*      0.2   Declarations of local variables
! 
INTEGER           :: IGPTOT
INTEGER           :: J1, JP, JI, JJ     ! loop index
INTEGER           :: ITAG

REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWORK           ! work array read in the file
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZWORKFA  
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZWORKALD_FULL   ! work array read in the file
REAL, DIMENSION(:,:),   ALLOCATABLE, TARGET :: ZGPTOT  ! work array read in the file
REAL, DIMENSION(:),     ALLOCATABLE :: ZGPTOTMX        ! work array read in the file
TYPE (SURFEX_FIELD_X), POINTER :: YLPFIELD (:)
LOGICAL :: LLNOREAD


!*      1.    Case of an horizontal field usually distributed on several proc

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('READ_SURFX2_ARO',0,ZHOOK_HANDLE)

KRESP = 0

PFIELD = 0.

IF (NBLOCK==0)  THEN 
  GOTO 999
ENDIF

IF (YSURFEX_CACHE_IN%LDUMMY) THEN
  PFIELD = 0.
  GOTO 999
ENDIF

ALLOCATE(ZGPTOT(NGPTOT,KL2))

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
!----------------------------------------------------------------------------
!*            Recovers field from buffer
!             --------------------------


  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,YLPFIELD,HREC)
 
  DO JP = 1, KL2
    ZGPTOT (:,JP) = YLPFIELD (JP)%P (:)
  END DO
ELSE IF (LFMREAD) THEN ! NBLOCK == 1

  CALL SURFEX_MPI_TAG (ITAG)

  ZGPTOT(:,:) = 0. 

  IF (MYPROC == 1) THEN

    IF (CFILETYPE=='FA') THEN

!*      1.1.1   Reading of the physical part of the field in the file
!* Reading of a field in GAUSSian GRID
      IGPTOT=MAX(NGPTOTG,NI*NJ)
      ALLOCATE(ZWORKFA(IGPTOT,KL2))
      ZWORKFA=0.
      CALL READ_SURFN_FA(HREC,IGPTOT,KL2,ZWORKFA,KRESP,HCOMMENT,HDIR)
      IF(LGAUSS) THEN
        ALLOCATE(ZWORKALD_FULL(NGPTOTG,KL2))
        ZWORKALD_FULL(:,:)=ZWORKFA(:,:)
      ELSE
       !* Adds E Aladin zone
       !dimension du tableau 1D Aladin total (C+I+E)
       ! E = 11 points
        IGPTOT=(NI+NEXTI)*(NJ+NEXTJ)
        ALLOCATE(ZWORKALD_FULL(IGPTOT,KL2))
        ZWORKALD_FULL(:,:)=0.
        J1=0
        DO JJ=1,NJ
         DO JI=1,NI
          ZWORKALD_FULL(J1+JI+(NI*(JJ-1)),:)=ZWORKFA(JI+(NI*(JJ-1)),:)
         END DO
         J1=J1+NEXTI
        END DO
      ENDIF
      DEALLOCATE(ZWORKFA)

    ELSE ! LFI

!*      1.1.2   Reading of the physical part of the field in the file
!* Reading of a field in 2D GRID (ALADIN ....)
!! Reading of a 3D field, masked (2 first dimensions) and with
!! 2 first dimensions packed into only 1 (results in a 2D array instead of 3D)

      ALLOCATE(ZWORK(NI,NJ,SIZE(PFIELD,2)))

      CALL READ_IN_LFI_X3(HREC,NI,NJ,KL2,ZWORK,KRESP,HCOMMENT)

!*   Adds E Aladin zone

!   dimension du tableau 1D Aladin total (C+I+E)
      IGPTOT=(NI+NEXTI)*(NJ+NEXTJ)
!   tableau contenant tout le domaine Aladin
      ALLOCATE(ZWORKALD_FULL(IGPTOT,KL2))
      ZWORKALD_FULL=0.
!   transvasement de la partie physique des champs MNH (partie hors points de
!   garde) dans la zone C+I du grand tableau Aladin
      DO JJ=1,NJ
        DO JI=1,NI
          ZWORKALD_FULL((JJ-1)*(NI+NEXTI)+JI,:) = ZWORK(JI,JJ,:)
        END DO
      END DO
      DEALLOCATE(ZWORK)

    ENDIF

!*      1.2   Distribution of each processor of its part of field

!decoupage par proc
!ZGPTOT est un tableau de taille NGPTOT qui contient la zone
!du champ total aladin associé au proc courant

    DO JP = 1, KL2
      CALL ARORDGP_SURF2(ITAG,CMODE,NGPTOT,ZGPTOT(:,JP),NOFFSET,NLUOUT,IGPTOT,ZWORKALD_FULL(:,JP))
    END DO

    DEALLOCATE(ZWORKALD_FULL)


  ELSE ! MYPROC /= 1

    DO JP = 1, KL2
      CALL ARORDGP_SURF2(ITAG,CMODE,NGPTOT,ZGPTOT(:,JP),NOFFSET,NLUOUT)
    END DO

  ENDIF

  CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_IN, ZGPTOT, HREC, CMASK)

!
!----------------------------------------------------------------------------
ELSE

  CALL ABOR1 ('READ_SURFX2_ARO: FIELD '//TRIM(HREC)//' COULD NOT BE READ')

ENDIF
!----------------------------------------------------------------------------
!
!*      3.    NPROMA loop on each processor
!             -----------------------------
!
!decoupage par bloc de NPROMA
!ZGPTOTMX est un tableau de taille NGPTOTMX qui contient la zone
!du champ du bloc NPROMA associee au proc courant
ALLOCATE(ZGPTOTMX(NKPROMA))

DO JP=1,KL2
  ZGPTOTMX=ZGPTOT(NINDX1:NINDX2,JP)
!
!
!*      4.    Packing of the field in a vector for the surface
!             ------------------------------------------------
!
!mask du tableau de taille FULL en fonction du type de surface
   CALL PACK_1D_1D(NMASK,ZGPTOTMX,PFIELD(:,JP))
!
END DO
!
DEALLOCATE(ZGPTOT)
DEALLOCATE(ZGPTOTMX)

999 CONTINUE

IF (LHOOK) CALL DR_HOOK('READ_SURFX2_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFX2_ARO

