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
!!        modularization in order to add the NPROMA loop (V. Masson) dec 2005
!!        Jun 2007 Reading a field from a GAUSSian Grid (ARPEGE field) - EAC A.Alias
!!        May 2008 Reading from a FA file for ARPEGE - A.Alias
!!        Jul 2010 use cache + cleaning P.Marguinaud
!!        Dec 2010 Reading from a FA file for ALADIN - A.Alias
!!        Jul 2011 Use YSURFEX_CACHE_IN + cleaning
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE , NLUOUT,  NMASK,            &
                          &  CMODE,                                   &
                          &  NGPTOTG,MYPROC,                          &
                          &  NI, NJ,                                  &
                          &  NEXTI, NEXTJ, NGPTOT, NOFFSET, CFILETYPE,&
                          &  NBLOCK, NPROMA, NINDX1, NINDX2, NKPROMA, &
                          &  LWRITE, LREAD,LGAUSS,                    &
                          &  SURFEX_FIELD_BUF_ADD,                    &
                          &  SURFEX_FIELD_BUF_GET,                    &
                          &  SURFEX_MPI_TAG,                          &
                          &  SURFEX_FIELD_BUF_EXIST,                  &
                          &  YSURFEX_CACHE_IN,                        &
                          &  LFMREAD
!
USE MODI_PACK_1D_1D
USE MODI_ABOR1_SFX

USE MODE_READ_SURF_FA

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
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
!                                                ! 'H' : field with
!                                                !       horizontal spatial dim.
!                                                ! '-' : no horizontal dim.

#include "arordgp_surf2.intfb.h"

!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string
INTEGER           :: J1, JI, JJ, IGPTOT
INTEGER           :: ITAG

REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORKFA  ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORKALD_FULL! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZGPTOT  ! work array read in the file
REAL, POINTER :: ZPFIELD(:)
LOGICAL :: LLNOREAD
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',0,ZHOOK_HANDLE)
KRESP = 0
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

  LLNOREAD = NBLOCK > 1
  IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

  IF (LLNOREAD) THEN

    CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,ZPFIELD,HREC)

!mask du tableau de taille FULL en fonction du type de surface
    CALL PACK_1D_1D(NMASK,ZPFIELD(NINDX1:NINDX2),PFIELD)

  ELSE IF (LFMREAD) THEN ! NBLOCK == 1

!ZGPTOT est un tableau de taille NGPTOT qui contient la zone
!du champ total aladin associé au proc courant
  ALLOCATE(ZGPTOT(NGPTOT))

    CALL SURFEX_MPI_TAG (ITAG)

    ZGPTOT=0.

    IF (MYPROC == 1) THEN

      IF (CFILETYPE=='FA') THEN
!*      1.1.1   Reading of the physical part of the field in the file 
!* Reading of any 1D field in GAUSSian GRID
          IGPTOT=MAX(NGPTOTG,NI*NJ)
          ALLOCATE(ZWORKFA(IGPTOT))
          CALL READ_SURFN_FA(HREC,IGPTOT,ZWORKFA(:),KRESP,HCOMMENT,HDIR)
          CALL ERROR_READ(NLUOUT,HREC,KRESP)
          IF(LGAUSS) THEN
            ALLOCATE(ZWORKALD_FULL(IGPTOT))
            ZWORKALD_FULL(:)=ZWORKFA(:)
          ELSE
          !* Adds E Aladin zone
          !dimension du tableau 1D Aladin total (C+I+E)
          ! E = NEXTI points
           IGPTOT=(NI+NEXTI)*(NJ+NEXTJ)
           ALLOCATE(ZWORKALD_FULL(IGPTOT))
           ZWORKALD_FULL(:)=0.
           J1=0
           DO JJ=1,NJ
            DO JI=1,NI
             ZWORKALD_FULL(J1+JI+(NI*(JJ-1)))=ZWORKFA(JI+(NI*(JJ-1)))
            END DO
            J1=J1+NEXTI
           END DO
        ENDIF
        DEALLOCATE(ZWORKFA)
    
      ELSE   ! LFI
    
!*      1.1.2   Reading of the physical part of the field in the file
!* Reading 2D field (ALADIN ...)

        ALLOCATE(ZWORK(NI,NJ))

        CALL READ_IN_LFI_X2(HREC,NI,NJ,ZWORK,KRESP,HCOMMENT)
!* Adds E Aladin zone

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

      CALL ARORDGP_SURF2(ITAG,CMODE,NGPTOT,ZGPTOT,NOFFSET,NLUOUT,IGPTOT,ZWORKALD_FULL)
      DEALLOCATE(ZWORKALD_FULL)
  

    ELSE ! MYPROC /= 1

      CALL ARORDGP_SURF2(ITAG,CMODE,NGPTOT,ZGPTOT,NOFFSET,NLUOUT)

    ENDIF

    CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,ZGPTOT,HREC)

!mask du tableau de taille FULL en fonction du type de surface
    CALL PACK_1D_1D(NMASK,ZGPTOT(NINDX1:NINDX2),PFIELD)

    DEALLOCATE(ZGPTOT)

  ELSE

    CALL ABOR1_SFX('READ_SURFX1_ARO: FIELD '//TRIM(HREC)//' COULD NOT BE READ')

  ENDIF

!-------------------------------------------------------------------------------
ELSEIF (HDIR=='A') THEN
!-------------------------------------------------------------------------------
!
!*      5.    Reading of a complete horizontal field
!             --------------------------------------

  CALL ABOR1_SFX('HDIR==A')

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
! Reading of any 1D field
!
  CALL ABOR1_SFX('HDIR==unknown')
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,SIZE(PFIELD),PFIELD(:),IGRID,ILENCH,HCOMMENT,KRESP)
    CALL ERROR_READ(NLUOUT,HREC,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    print*, 'read_surfx1_aro : HDIR=autre ajouter la routine pour lire un champ 1D dans un FA HREC=',HREC
      STOP
  END IF

ENDIF

IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFX1_ARO
