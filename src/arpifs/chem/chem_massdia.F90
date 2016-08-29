SUBROUTINE CHEM_MASSDIA(YDGEOMETRY,YDGFL,YDSURF,YDSPEC)

!***** CHEM_MASSDIA
!
!**   PURPOSE.
!     --------
!     Calculate total integral of CHEM 3D tracers, tendencies and fluxes for
!     monitoring mass conversation, use GFLT  
!
!**   INTERFACE.
!     ----------
!              *CHEM_MASSDIA 
!
!
!        Explicit arguments :
!        --------------------
!        none
!
!
!     AUTHOR.
!     -------
!     2009-12-02  J. Flemming
!
!     MODIFICATIONS.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!-----------------------------------------------------------------------
 
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE YOMMP0   , ONLY : MYPROC
USE YOMCST   , ONLY : RPI, RA
USE YOMCT3   , ONLY : NSTEP
USE YOMCHEM  , ONLY : YRCHEM, IEXTR_PH, IEXTR_WD, IEXTR_EM, IEXTR_NG, IEXTR_ROH,&
 & IEXTR_CH, IEXTR_FE, IEXTR_ROH_TROP, IEXTR_DD, IEXTR_CHEMX
USE YOMDPHY  , ONLY : YRDPHY
USE TM5_CHEM_MODULE , ONLY : NRJ, NBUD_EXTRA_CHEM,NBUD_EXTRA, RATNAM, CHEM_BUDG
USE TM5_PHOTOLYSIS_NEW , ONLY : NPHOTO
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE YOMRIP   , ONLY : YRRIP

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPEC
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM):: IERROR, ICHEM,  I, IGFL, JGFL, JSTGLO, ICHEMDV, ICHEMFLX, ICHEMSCAV, IPHOTO
INTEGER(KIND=JPIM):: ICEND, ISTC, IBL, JLEV, J, JR, ICASE, ICCASE 

INTEGER(KIND=JPIM), PARAMETER :: ICCASEMAX=24

REAL (KIND=JPRB) ::  ZPRH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)  ! (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG+1) 
REAL (KIND=JPRB), ALLOCATABLE ::  ZDELP(:,:,:)  ! (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG+1,IBLK) 
REAL (KIND=JPRB), ALLOCATABLE ::  ZPRESH(:,:,:)  ! (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,IBLK) 
REAL (KIND=JPRB), ALLOCATABLE ::  ZTC(:,:,:)  ! (YDGEOMETRY%YRDIM%NPROMA,IBLK) 
REAL(KIND=JPRB),  ALLOCATABLE ::  ZLOCGP(:,:,:)  ! (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG, NGPBLKS2) 
REAL(KIND=JPRB),  ALLOCATABLE ::  ZWORK(:)

REAL(KIND=JPRB) :: ZPTROP
REAL(KIND=JPRB) :: ZERSFC, ZDELTA, ZRESIDUAL   
REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=8), DIMENSION(ICCASEMAX), PARAMETER ::&
             & CLCASEN =(/'TOT_MASS','TRP_MASS','NEG_MASS','EMIS_FLX','DDEP_FLX','WDEP_FLX','CHEM_TND','NEGA_FIX','FLUX_ERR','EMIS_ATM',&
! Detailed chemistry related budgets (LCHEM_DIAC)
             & 'ROH_TEND','ROH_TROP','PHO_TEND','PHO_TROP',&
             & 'TRPMS_NH','TRPMS_SH',&
! Reaction budgets specifically for NH- and SH-extratropics...
             & 'ROH_TRNH','ROH_TRSH','PHO_TRNH','PHO_TRSH',&
! Additional chemistry budgets (O3 budget, heterogeneous reactions, ...)
             & 'CHX_TEND','CHX_TROP','CHX_TRNH','CHX_TRSH' /)
REAL(KIND=JPRB),  DIMENSION(3,ICCASEMAX)       :: ZTM
REAL(KIND=JPRB),  DIMENSION(120), SAVE  :: ZINIMASS, ZCORMASS, ZSCALMASS  
CHARACTER(LEN=17) :: CLNAME 

LOGICAL,  DIMENSION(ICCASEMAX)       :: LLBDG 

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gphpre.intfb.h"
#include "gptco3.intfb.h"
#include "gpnorm1.intfb.h"
#include "speree.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHEM_MASSDIA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDVAB=>YDGEOMETRY%YRVAB,  &
 & YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP,  &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, &
  & YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NAERO=>YGFL%NAERO, NCHEM=>YGFL%NCHEM, NUMFLDS=>YGFL%NUMFLDS, &
 & YAERO=>YGFL%YAERO, YCHEM=>YGFL%YCHEM, YCOMP=>YGFL%YCOMP, &
 & IEXTR_FREE=>YRCHEM%IEXTR_FREE, LCHEM_DIAC=>YRCHEM%LCHEM_DIAC, &
 & SMASSCOR=>YRCHEM%SMASSCOR, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NCEXTR=>YRDPHY%NCEXTR, NVEXTR=>YRDPHY%NVEXTR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & TSTEP=>YRRIP%TSTEP, &
 & SD_XA=>YDSURF%SD_XA)

!-----------------------------------------------------------------------

! test if extra fields are defined 
IF ( NVEXTR < IEXTR_FE ) THEN
  CALL ABOR1(" NOT ENOUGH EXTRA FIELDS FOR LCHEM_DIA ")
ENDIF
IF (NCHEM + NAERO > NCEXTR) THEN
  WRITE(NULOUT,*) ' NOT ENOUGH LEVELS IN EXTRA field ',NCHEM, NCEXTR
  CALL ABOR1(" NOT ENOUGH LEVELS IN EXTRA field ")
ENDIF
IF (LCHEM_DIAC) THEN
  ! check dimensions of extra fields    
  IF ( NVEXTR < IEXTR_CHEMX ) THEN
    CALL ABOR1(" NOT ENOUGH EXTRA FIELDS FOR LCHEM_DIAC ")
  ENDIF
ENDIF

! set ICCASE - number of diagnostics output for each species
! additional diagnostics output below ('CHX_TEND','CHX_TROP','CHX_TRNH','CHX_TRSH' ) ! to be coded, not in species loop 

! standard output, budget contributions only
ICCASE = 10

LLBDG(:)=.FALSE.  
LLBDG(3:10) =.TRUE.  

! more diagnostics
IF (LCHEM_DIAC)  ICCASE=ICCASEMAX-4

! allocate work array
IF(.NOT.(ALLOCATED(ZLOCGP)))ALLOCATE(ZLOCGP(NPROMA,NFLEVG,NGPBLKS),STAT=IERROR)

! allocate half level pressures for conversions
IF(.NOT.(ALLOCATED(ZPRESH)))ALLOCATE(ZPRESH(NPROMA,0:NFLEVG,NGPBLKS),STAT=IERROR)
IF(.NOT.(ALLOCATED(ZDELP)))ALLOCATE(ZDELP(NPROMA,NFLEVG,NGPBLKS),STAT=IERROR)
IF(.NOT.(ALLOCATED(ZWORK)))ALLOCATE(ZWORK(NGPTOT),STAT=IERROR)

! total column
IF(.NOT.(ALLOCATED(ZTC))) ALLOCATE( ZTC(NPROMA,ICCASE,NGPBLKS), STAT=IERROR )


! convert surface pressure to gridpoint, store in zwork
CALL SPEREE(YDGEOMETRY,1,1,YDSPEC%SP,ZWORK)
  
ZPRESH(:,:,:) = 0.0_JPRB
ZDELP(:,:,:) = 0.0_JPRB
ZPRH(:,:) = 0.0_JPRB

! calculate p and delta p
DO JSTGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  ISTC=1
  IBL=(JSTGLO-1)/NPROMA+1
  DO J=ISTC,ICEND
    ZPRH(J,NFLEVG) = EXP(ZWORK(JSTGLO-1+J))  
  ENDDO

  CALL GPHPRE(NPROMA,NFLEVG,ISTC,ICEND,YDVAB,ZPRH)
  DO I=1, NFLEVG
    ZDELP(ISTC:ICEND,I,IBL)=  ZPRH(ISTC:ICEND,I) - ZPRH(ISTC:ICEND,I-1)
    ZPRESH(ISTC:ICEND,I,IBL)=  ZPRH(ISTC:ICEND,I) 
  ENDDO
ENDDO

!loop over species
DO ICHEM=1,NCHEM + NAERO  

! find array positions
  IGFL=0
  ICHEMFLX=0 
  ICHEMDV=0  
  ICHEMSCAV=0  
  IPHOTO=0
  CLNAME='XXXXXXXXXX'

  ! chemistry array
  !IF ( TRIM(YCHEM(ICHEM)%CNAME) == "PSC" ) CYCLE  

   !Find species within GFL range 
  IF ( ICHEM <= NCHEM ) THEN 
    CLNAME=YCHEM(ICHEM)%CNAME 
    DO JGFL=1,NUMFLDS
      IF( YCOMP(JGFL)%IGRBCODE == YCHEM(ICHEM)%IGRBCODE ) IGFL=JGFL
    ENDDO

    IF (IGFL == 0_JPIM) THEN
      CALL ABOR1(" chem not found" // CLNAME )   
    ENDIF  

  ! Find emissions flux within surface fields 
    IF( YCHEM(ICHEM)%IGRIBSFC > 0 .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH4'  ) ICHEMFLX = ICHEM 

  ! Find deposition velocity within surface fields 
    IF( YCHEM(ICHEM)%IGRIBDV > 0) ICHEMDV = ICHEM 

  ! Find wet deposition species in levels in extra field 3 
    IF( YCHEM(ICHEM)%HENRYA > 0) ICHEMSCAV = ICHEM 

    DO JR = 1, NPHOTO 
      IF (NRJ(JR) == ICHEM ) IPHOTO = JR 
    ENDDO
! find pointer foer aerosols 
   ELSE
     CLNAME=YAERO(ICHEM-NCHEM)%CNAME 
     DO JGFL=1,NUMFLDS
       IF( YCOMP(JGFL)%IGRBCODE == YAERO(ICHEM-NCHEM)%IGRBCODE ) IGFL=JGFL
     ENDDO
!    no trigger available - so always compute 
     ICHEMSCAV = ICHEM
     ICHEMFLX = ICHEM
     ICHEMDV = ICHEM
   ENDIF 

! loop over differen contributions to mass budget
  DO ICASE= 1,ICCASE

    ZTC(:,ICASE,:)=0.0_JPRB

    SELECT CASE (TRIM( CLCASEN(ICASE))) 

    CASE ('TOT_MASS' ) 
 
!   copy GFL field to local array 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YCOMP(IGFL)%MP, IBL)   
           ENDDO
         ENDDO
       ENDDO
 ! calculate total col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL),&
        & ZLOCGP(:,:,IBL),ZTC(:,ICASE,IBL))

       ENDDO

  CASE ('TRP_MASS' ) 
!   copy tropospheric GFL field to local array 

       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1

         DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YDGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP) THEN
        ! in stratosphere set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE
                ! in troposphere fill with actual conc.
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YCOMP(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL),&
        & ZLOCGP(:,:,IBL),ZTC(:,ICASE,IBL))

       ENDDO

  CASE ('TRPMS_NH' ) 
!   copy tropospheric GFL field over extra-tropical  NH to local array 

       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1

         DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YDGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP .OR. YDGSGEOM_NB%GELAT(J+JSTGLO-1) < (0.1667_JPRB * RPI) ) THEN
        ! in stratosphere and outside extra-tropical NH set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE 
                ! in extra-trop NH troposphere fill with actual conc.  
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YCOMP(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col over NH
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL),&
        & ZLOCGP(:,:,IBL),ZTC(:,ICASE,IBL))

       ENDDO

  CASE ('TRPMS_SH' ) 
!   copy tropospheric GFL field over extra-tropical SH to local array 
       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1

         DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YDGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP .OR. YDGSGEOM_NB%GELAT(J+JSTGLO-1) > (-0.1667_JPRB * RPI) ) THEN
                ! in stratosphere and outside extra-tropical SH set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE 
                ! in extra-trop SH troposphere fill with actual conc.  
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YCOMP(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col over SH
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL),&
        & ZLOCGP(:,:,IBL),ZTC(:,ICASE,IBL))

       ENDDO

   CASE ('NEG_MASS' )
!   copy GFL field to local array
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZLOCGP(J,JLEV,IBL) =0.0_JPRB
              ZLOCGP(J,JLEV,IBL) = MIN(ZLOCGP(J,JLEV,IBL) , GFL(J,JLEV,YCOMP(IGFL)%MP, IBL))
           ENDDO
         ENDDO
       ENDDO

 ! caluclate total col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
         CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL),&
        & ZLOCGP(:,:,IBL),ZTC(:,ICASE,IBL))      
       ENDDO

   CASE ('EMIS_FLX' )

      IF (ICHEMFLX > 0 ) THEN 
! map emissions flux into local array 
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          ISTC=1
          IBL=(JSTGLO-1)/NPROMA+1
          DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = (SD_XA(J,ICHEMFLX,IEXTR_EM,IBL))  
          ENDDO
        ENDDO
      ENDIF

  CASE ('EMIS_ATM' )
!     add air craft emissions 
     IF( TRIM(CLNAME) == "NO")  THEN
      !   3D NO emissions are accumulated in PEXTRA(:,IEXTR_FREE(1,1:2),IEXTR_EM) 
      !   map emissions flux into local array 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,IEXTR_FREE(1,1),IEXTR_EM,IBL) + SD_XA(J,IEXTR_FREE(1,2),IEXTR_EM,IBL)  
        ENDDO
      ENDDO
    ENDIF
    IF( TRIM(CLNAME) == "CH4")  THEN
    !      see chem_main , UBC CH4 are stored in IEXTR_FREE(1,3) 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,IEXTR_FREE(1,3),IEXTR_EM,IBL)   
        ENDDO
      ENDDO
    ENDIF
    IF( TRIM(CLNAME) == "HNO3")  THEN
!     see chem_main , UBC HNO3 are strored in IEXTR_FREE(1,4) 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,IEXTR_FREE(1,4),IEXTR_EM,IBL)   
        ENDDO
      ENDDO
    ENDIF


  CASE ('DDEP_FLX' )

    IF (ICHEMDV > 0  ) THEN 
!   map emissions flux into local array 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = (SD_XA(J,ICHEMDV,IEXTR_DD,IBL))  
        ENDDO
      ENDDO
    ENDIF


  CASE ('WDEP_FLX' ) 

    IF (ICHEMSCAV > 0 ) THEN 
! map wet depsition flux from extr2d field into local array 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
           ZTC(J,ICASE,IBL)= SD_XA(J,ICHEMSCAV,IEXTR_WD,IBL) 
        ENDDO
      ENDDO
    ENDIF 
  
   CASE ('CHEM_TND' ) 
 
       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1
         DO J=ISTC,ICEND
           ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_CH, IBL)   
         ENDDO
       ENDDO

  CASE ('ROH_TEND' ) 
 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH, IBL)   
        ENDDO
      ENDDO
       
 CASE ('ROH_TROP' ) 
 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
        ENDDO
      ENDDO       

  CASE ('ROH_TRNH' ) 
! reaction budget with OH, tropospheric NH-extra-tropics only
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) > (0.1667_JPRB * RPI)) THEN 
            ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
          ELSE
            ZTC(J,ICASE,IBL) = 0._JPRB
          ENDIF
        ENDDO
      ENDDO       
 
  CASE ('ROH_TRSH' ) 
! reaction budget with OH, tropospheric SH-extra-tropics only
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) < (-0.1667_JPRB * RPI)) THEN 
            ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
          ELSE
            ZTC(J,ICASE,IBL) = 0._JPRB
          ENDIF
        ENDDO
      ENDDO       

  CASE ('PHO_TEND' ) 
    IF (IPHOTO > 0 ) THEN 
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,IPHOTO,IEXTR_PH, IBL)   
        ENDDO
      ENDDO
    ENDIF

  CASE ('PHO_TROP' ) 
     IF (IPHOTO > 0 ) THEN 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,IPHOTO+NPHOTO,IEXTR_PH, IBL)   
        ENDDO
       ENDDO
    ENDIF

  CASE ('PHO_TRNH' ) 
 ! reaction budget of photolysis, tropospheric NH-extra-tropics only
     IF (IPHOTO > 0 ) THEN 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) > (0.1667_JPRB * RPI)) THEN 
            ZTC(J,ICASE,IBL) = SD_XA(J,NPHOTO+IPHOTO,IEXTR_PH, IBL)   
          ELSE
            ZTC(J,ICASE,IBL) = 0._JPRB
          ENDIF
        ENDDO
       ENDDO
     ENDIF 
 
 CASE ('PHO_TRSH' ) 
! reaction budget of photolysis, tropospheric SH-extra-tropics only
     IF (IPHOTO > 0 ) THEN 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) < (-0.1667_JPRB * RPI)) THEN 
            ZTC(J,ICASE,IBL) = SD_XA(J,IPHOTO+NPHOTO,IEXTR_PH, IBL)   
          ELSE
            ZTC(J,ICASE,IBL) = 0._JPRB
          ENDIF
        ENDDO
       ENDDO   
     ENDIF 

  CASE ('NEGA_FIX' )

! negative fix addition is stored in extra field iextr_ng , level indicates species 
       
! copy GFL field to local array
       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1
         DO J=ISTC,ICEND
            ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_NG, IBL)
         ENDDO
       ENDDO

  CASE ('FLUX_ERR' )

! negative fix addition is stored in extra field iextr_ng , level indicates species 
       
! copy GFL field to local array

       DO JSTGLO=1,NGPTOT,NPROMA
         ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
         ISTC=1
         IBL=(JSTGLO-1)/NPROMA+1
         DO J=ISTC,ICEND
           ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_FE, IBL)
         ENDDO
       ENDDO

  CASE DEFAULT 

    CALL ABOR1(" budget option not found: " // TRIM( CLCASEN(ICASE)))   

  END SELECT  

  ENDDO ! ICASE

  CALL GPNORM1(YDGEOMETRY,ZTC,ICCASE,.FALSE.,PNORMS=ZTM)

  ! output 
  IF (MYPROC == 1) THEN  

    ! multiply total ZTC by grid box area (estimate)
    ! does gaw also include reduced gaussian gris size ???? 
    ! earth surface in m**2
    ! convert in Tg

    ZERSFC=4.0_JPRB * RPI * RA * RA * 0.000000001_JPRB


    ZTM(1,1:ICCASE) = ZTM(1,1:ICCASE) * ZERSFC 

       
    ! set initial values 
    IF (NSTEP == 0 ) THEN
      IF (NCHEM > 120 )  CALL ABOR1(" increase dimension of ZACC in CHEM_MASSDIA " )   
      !  ZINIMASS(ICHEM) = PMASS(ICHEM) * ZERSFC   
      ZINIMASS(ICHEM) =  ZTM(1,1)
      ZCORMASS(ICHEM) = 0.0_JPRB
      ZSCALMASS(ICHEM) =  ZINIMASS(ICHEM) 
      ! time step greater zero   
    ELSE

      ! write header 
      IF(ICHEM == 1 .AND. NSTEP == 1 ) WRITE(NULOUT,'(3a13,30a16)') ' MASSDIA ', ' NAME ', '  SIM_HOUR ',CLCASEN(1:ICCASE),&
     &    'MASS_CHG', 'RESIDUAL','MASS_CHG_r', 'RESIDUAL_r', ' SLMASS_ERR '     

      ! calculate total mass change in time step
      ZDELTA=ZTM(1,1)-ZINIMASS(ICHEM)
      ZRESIDUAL=ZDELTA
     
      ! accumulated mass fixer contribution (applied or not)
      ZCORMASS(ICHEM)=ZCORMASS(ICHEM) + SMASSCOR(IGFL) * ZERSFC  

      ! calculate residual  (mass increase minus (accumulated) fluxes / tendencies / corrections)
      DO ICASE=1,ICCASE
        IF ( LLBDG(ICASE) )  ZRESIDUAL=ZRESIDUAL-ZTM(1,ICASE)
      ENDDO   
       
      ! IF ( .NOT. ( YCHEM(ICHEM)%LMASSFIX .AND. YCHEM(ICHEM)%LADV ) )  ZRESIDUAL = ZRESIDUAL +  ZCORMASS(ICHEM) 

      ! to avoid zero mass or strong dependance on diurnal cycle take average mass between start and nstep 
      ZSCALMASS(ICHEM)  =  ( ZSCALMASS(ICHEM)*FLOAT(NSTEP) + ZTM(1,1) ) / FLOAT(NSTEP + 1 )  
      IF ( ZSCALMASS(ICHEM)  == 0.0_JPRB)  ZSCALMASS(ICHEM) = -99999.9
      ! write to nulout 
      WRITE(NULOUT,'(a10,a17,f10.2,30e16.8)') 'MASSDIA1 ', CLNAME, (NSTEP*TSTEP)/3600.0_JPRB,&
     &  ZTM(1,1:ICCASE), ZDELTA, ZRESIDUAL,&
     & 100.0_JPRB*ZDELTA / ZSCALMASS(ICHEM),100.0_JPRB*ZRESIDUAL / ZSCALMASS(ICHEM) ,ZCORMASS(ICHEM)        
    ENDIF
! do we need a barrier here
  ENDIF  

ENDDO ! ICHEM 


! separate output for ozone diagnostics - loop over NBUD_EXTRA, all values in one row
IF (LCHEM_DIAC .AND. NSTEP > 0) THEN
! all budget 
  DO ICASE = 1, NBUD_EXTRA
!  ! Extra chemistry reaction budgets
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,ICASE,IEXTR_CHEMX, IBL)   
        ENDDO
       ENDDO
   ENDDO 

   CALL GPNORM1(YDGEOMETRY,ZTC,ICCASE,.FALSE.,PNORMS=ZTM)
   IF (MYPROC == 1) THEN
      ! write header 
      IF(NSTEP == 1 ) WRITE(NULOUT,'(3a10,20a16)')&
       & ' OZONBUD ', ' REGION ', '  SIM_HOUR ',RATNAM(CHEM_BUDG(1:NBUD_EXTRA_CHEM)),"JO2","JA_CH2O"

      ZTM(1,1:NBUD_EXTRA) = ZTM(1,1:NBUD_EXTRA) * ZERSFC 

      WRITE(NULOUT,'(2a10,f10.2,30e16.8)') 'OZONBUD ', 'ALL', (NSTEP*TSTEP)/3600.0_JPRB,&
     &  ZTM(1,1:NBUD_EXTRA)
   ENDIF 

! trop budget 
  DO ICASE = 1, NBUD_EXTRA
!  ! Extra chemistry reaction budgets
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          ZTC(J,ICASE,IBL) = SD_XA(J,ICASE+NBUD_EXTRA,IEXTR_CHEMX, IBL)
        ENDDO
       ENDDO
   ENDDO


   CALL GPNORM1(YDGEOMETRY,ZTC,ICCASE,.FALSE.,PNORMS=ZTM)
   IF (MYPROC == 1) THEN

      ZTM(1,1:NBUD_EXTRA) = ZTM(1,1:NBUD_EXTRA) * ZERSFC

      WRITE(NULOUT,'(2a10,f10.2,30e16.8)') 'OZONBUD ', 'TROP', (NSTEP*TSTEP)/3600.0_JPRB,&
     &  ZTM(1,1:NBUD_EXTRA)
   ENDIF

! extra chemistry budget, tropospheric NH-extra-tropics only
  DO ICASE = 1, NBUD_EXTRA
!  ! Extra chemistry reaction budgets
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
          IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) > (0.1667_JPRB * RPI)) THEN 
            ZTC(J,ICASE,IBL) = SD_XA(J,ICASE+NBUD_EXTRA,IEXTR_CHEMX, IBL)   
          ELSE
            ZTC(J,ICASE,IBL) = 0._JPRB
          ENDIF
        ENDDO
       ENDDO
   ENDDO


   CALL GPNORM1(YDGEOMETRY,ZTC,ICCASE,.FALSE.,PNORMS=ZTM)
   IF (MYPROC == 1) THEN

      ZTM(1,1:NBUD_EXTRA) = ZTM(1,1:NBUD_EXTRA) * ZERSFC

      WRITE(NULOUT,'(2a10,f10.2,30e16.8)') 'OZONBUD ', 'TRNH', (NSTEP*TSTEP)/3600.0_JPRB,&
     &  ZTM(1,1:NBUD_EXTRA)
   ENDIF


! trop budget SH extratropics 
  DO ICASE = 1, NBUD_EXTRA
!  ! Extra chemistry reaction budgets
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        DO J=ISTC,ICEND
           IF (YDGSGEOM_NB%GELAT(J+JSTGLO-1) < (-0.1667_JPRB * RPI)) THEN 
             ZTC(J,ICASE,IBL) = SD_XA(J,ICASE+NBUD_EXTRA,IEXTR_CHEMX, IBL)   
           ELSE
             ZTC(J,ICASE,IBL) = 0._JPRB
           ENDIF
        ENDDO
       ENDDO
   ENDDO

   CALL GPNORM1(YDGEOMETRY,ZTC,ICCASE,.FALSE.,PNORMS=ZTM)
   IF (MYPROC == 1) THEN

      ZTM(1,1:NBUD_EXTRA) = ZTM(1,1:NBUD_EXTRA) * ZERSFC

      WRITE(NULOUT,'(2a10,f10.2,30e16.8)') 'OZONBUD ', 'TRSH', (NSTEP*TSTEP)/3600.0_JPRB,&
     &  ZTM(1,1:NBUD_EXTRA)
   ENDIF
ENDIF 

IF (ALLOCATED(ZDELP)  ) DEALLOCATE (ZDELP)
IF (ALLOCATED(ZPRESH) ) DEALLOCATE (ZPRESH)
IF (ALLOCATED(ZLOCGP) ) DEALLOCATE (ZLOCGP)
IF (ALLOCATED(ZTC) )    DEALLOCATE (ZTC)

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_MASSDIA',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_MASSDIA
