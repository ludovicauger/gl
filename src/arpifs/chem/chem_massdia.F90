
SUBROUTINE CHEM_MASSDIA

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
 
  USE PARKIND1  ,ONLY : JPIM     ,JPRB

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  USE YOMLUN   , ONLY : NULOUT

  USE YOMGEM   , ONLY : NGPTOT

  USE YOMVERT  , ONLY : YRVAB     

  USE YOM_YGFL , ONLY : YGFL, YGFLC, YCHEM, NCHEM

  USE YOMDIM   , ONLY : NPROMA, NGPBLKS 

  USE YOMDIMV  , ONLY : NFLEVG

  USE YOMGFL   , ONLY : GFL 

  USE YOMMP0   , ONLY : MYPROC
 
  USE SURFACE_FIELDS_MIX, ONLY : SD_XA

  USE YOMGC, ONLY : YRGSGEOM_NB 
 
  USE YOMCST   , ONLY : RPI, RA

  USE YOMSP    , ONLY : SPSP
 
  USE YOMCT3   , ONLY : NSTEP

  USE YOMDYN   , ONLY : TSTEP

  USE CHEM_MIX, ONLY :  LCHEM_DIAC, SMASSCOR, IEXTR_EM, IEXTR_DD, IEXTR_WD, IEXTR_CH, IEXTR_NG, IEXTR_FE, &
 &                       IEXTR_ROH, IEXTR_PH, IEXTR_ROH_TROP, IEXTR_PH_TROP

 USE YOMDPHY  , ONLY : NVEXTR, NCEXTR

  IMPLICIT NONE

! Local Variables
  INTEGER(KIND=JPIM):: IERROR, ICHEM,  I, IGFL, JGFL, JSTGLO, ICHEMDV, ICHEMFLX, ICHEMSCAV
  INTEGER(KIND=JPIM):: ICEND, ISTC, IBL, JLEV, J, ICASE, ICCASE 

  INTEGER(KIND=JPIM), PARAMETER :: ICCASEMAX=20

  REAL (KIND=JPRB) ::  ZPRH(NPROMA,0:NFLEVG)  ! (NPROMA,NFLEVG+1) 
  REAL (KIND=JPRB), ALLOCATABLE ::  ZDELP(:,:,:)  ! (NPROMA,NFLEVG+1,IBLK) 
  REAL (KIND=JPRB), ALLOCATABLE ::  ZPRESH(:,:,:)  ! (NPROMA,NFLEVG,IBLK) 
  REAL (KIND=JPRB), ALLOCATABLE ::  ZTC(:,:,:)  ! (NPROMA,IBLK) 
  REAL(KIND=JPRB),  ALLOCATABLE ::  ZLOCGP(:,:,:)  ! (NPROMA,NFLEVG, NGPBLKS2) 
  REAL(KIND=JPRB),  ALLOCATABLE ::  ZWORK(:)

  REAL(KIND=JPRB) :: ZPTROP
  REAL(KIND=JPRB) :: ZERSFC, ZDELTA, ZRESIDUAL   
  REAL(KIND=JPRB) :: ZHOOK_HANDLE


  CHARACTER(LEN=8), DIMENSION(ICCASEMAX), PARAMETER :: & 
  &  CLCASEN =(/'TOT_MASS','TRP_MASS','NEG_MASS','EMIS_FLX','DDEP_FLX','WDEP_FLX','CHEM_TND','NEGA_FIX','FLUX_ERR','EMIS_ATM', &
  &             'ROH_TEND','ROH_TROP','PHO_TEND','PHO_TROP', &
  &             'TRPMS_NH','TRPMS_SH', &
  &             'ROH_TRNH','ROH_TRSH','PHO_TRNH','PHO_TRSH' /)
  REAL(KIND=JPRB),  DIMENSION(3,ICCASEMAX)       :: ZTM
  REAL(KIND=JPRB),  DIMENSION(120), SAVE  :: ZINIMASS, ZCORMASS, ZSCALMASS  
  CHARACTER(LEN=10) :: CLNAME 

  LOGICAL,  DIMENSION(ICCASEMAX)       :: LLBDG 

#include "abor1.intfb.h"
#include "gppreh.intfb.h"
#include "gptco3.intfb.h"
#include "gpnorm1.intfb.h"
#include "speree.intfb.h"

!################  subroutine start ################

IF (LHOOK) CALL DR_HOOK('CHEM_MASSDIA',0,ZHOOK_HANDLE)

! test if extra fields are defined 
  IF ( NVEXTR < IEXTR_FE ) THEN
     CALL ABOR1(" NOT ENOUGH EXTRA FIELDS FOR LCHEM_DIA ")
  ENDIF
  IF (NCHEM + 2 > NCEXTR) THEN
    WRITE(NULOUT,*) ' NOT ENOUGH LEVELS IN EXTRA field ',NCHEM, NCEXTR
    CALL ABOR1(" NOT ENOUGH LEVELS IN EXTRA field ")
  ENDIF
  IF (LCHEM_DIAC) THEN
     ! check dimensions of extra fields    
    IF ( NVEXTR < IEXTR_PH_TROP ) THEN
      CALL ABOR1(" NOT ENOUGH EXTRA FIELDS FOR LCHEM_DIAC ")
    ENDIF
  ENDIF

! set ICCASE - number of budget contributions
  ICCASE = ICCASEMAX - 4 -6

  LLBDG(:)=.FALSE.  
  LLBDG(3:ICCASEMAX - 4 -6) =.TRUE.  

  IF (LCHEM_DIAC)  ICCASE=ICCASEMAX

! allocate work array
  IF(.NOT.(ALLOCATED(ZLOCGP)))ALLOCATE(ZLOCGP(NPROMA,NFLEVG,NGPBLKS),STAT=IERROR)

! allocate half level pressures for conversions
  IF(.NOT.(ALLOCATED(ZPRESH)))ALLOCATE(ZPRESH(NPROMA,0:NFLEVG,NGPBLKS),STAT=IERROR)
  IF(.NOT.(ALLOCATED(ZDELP)))ALLOCATE(ZDELP(NPROMA,NFLEVG,NGPBLKS),STAT=IERROR)
  IF(.NOT.(ALLOCATED(ZWORK)))ALLOCATE(ZWORK(NGPTOT),STAT=IERROR)

! total column
  IF(.NOT.(ALLOCATED(ZTC))) ALLOCATE( ZTC(NPROMA,ICCASE,NGPBLKS), STAT=IERROR )


! convert surface pressure to gridpoint, store in zwork
  CALL SPEREE(1,1,SPSP,ZWORK)
  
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

       ! ky: call to GPPREH must be replaced by:
       ! CALL GPHPRE(NPROMA,NFLEVG,ISTC,ICEND,YRVAB,ZPRH)
       CALL GPPREH(NPROMA,ISTC,ICEND, NFLEVG, YRVAB%VAH,YRVAB%VBH, ZPRH(:,:))
       DO I=1, NFLEVG
         ZDELP(ISTC:ICEND,I,IBL)=  ZPRH(ISTC:ICEND,I) - ZPRH(ISTC:ICEND,I-1)
         ZPRESH(ISTC:ICEND,I,IBL)=  ZPRH(ISTC:ICEND,I) 
       ENDDO
   ENDDO

!loop over species
DO ICHEM=1,NCHEM  

! find array positions
  IGFL=0
  ICHEMFLX=0 
  ICHEMDV=0  
  ICHEMSCAV=0  
  CLNAME='XXXXXXXXXX'

  CLNAME=YCHEM(ICHEM)%CNAME 
 ! chemistry array
   !IF ( TRIM(YCHEM(ICHEM)%CNAME) == "PSC" ) CYCLE  

    !Find species within GFL range 
   IGFL=0 
   DO JGFL=1,YGFL%NUMFLDS
     IF( YGFLC(JGFL)%IGRBCODE == YCHEM(ICHEM)%IGRBCODE ) IGFL=JGFL
   ENDDO

  IF (IGFL == 0_JPIM) THEN
       CALL ABOR1(" chem not found" // CLNAME )   
  ENDIF  

  ! Find emissions flux within surface fields 
  IF( YCHEM(ICHEM)%IGRIBSFC > 0 ) ICHEMFLX = ICHEM 

  ! Find deposition velocity within surface fields 
  IF( YCHEM(ICHEM)%IGRIBDV > 0) ICHEMDV = ICHEM 

  ! Find wet deposition species in levels in extra field 3 
  IF( YCHEM(ICHEM)%HENRYA > 0) ICHEMSCAV = ICHEM 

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
              ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YGFLC(IGFL)%MP, IBL)   
           ENDDO
         ENDDO
       ENDDO
 ! calculate total col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL), & 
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
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YRGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP) THEN
        ! in stratosphere set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE
                ! in troposphere fill with actual conc.
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YGFLC(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL), & 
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
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YRGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP .OR. YRGSGEOM_NB%GELAT(J+JSTGLO-1) < (0.1667_JPRB * RPI) ) THEN
        ! in stratosphere and outside extra-tropical NH set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE 
                ! in extra-trop NH troposphere fill with actual conc.  
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YGFLC(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col over NH
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL), & 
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
              ZPTROP=23000_JPRB - 14800_JPRB * (COS(YRGSGEOM_NB%GELAT(J+JSTGLO-1)))**4_JPIM
              IF (ZPRESH(J,JLEV,IBL) < ZPTROP .OR. YRGSGEOM_NB%GELAT(J+JSTGLO-1) > (-0.1667_JPRB * RPI) ) THEN
                ! in stratosphere and outside extra-tropical SH set concentrations to zero
                ZLOCGP(J,JLEV,IBL) = 0._JPRB
              ELSE 
                ! in extra-trop SH troposphere fill with actual conc.  
                ZLOCGP(J,JLEV,IBL) = GFL(J,JLEV,YGFLC(IGFL)%MP, IBL)   
              ENDIF
           ENDDO
         ENDDO
       ENDDO
 ! calculate partial tropospheric col over SH
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
        CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL), & 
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
              ZLOCGP(J,JLEV,IBL) = MIN(ZLOCGP(J,JLEV,IBL) , GFL(J,JLEV,YGFLC(IGFL)%MP, IBL))
           ENDDO
         ENDDO
       ENDDO

 ! caluclate total col
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
         CALL GPTCO3(NPROMA,ISTC,ICEND, NFLEVG,ZDELP(:,:,IBL), &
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
!   add air craft emissions 
   IF( TRIM(CLNAME) == "NO")  THEN
!     3D NO emissions are accumulated in PEXTRA(:,NCHEM+1/2,IEXTR_EM) 
!     map emissions flux into local array 
     DO JSTGLO=1,NGPTOT,NPROMA
       ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
       ISTC=1
       IBL=(JSTGLO-1)/NPROMA+1
       DO J=ISTC,ICEND
         ZTC(J,ICASE,IBL) = SD_XA(J,NCHEM+1,IEXTR_EM,IBL) + SD_XA(J,NCHEM+2,IEXTR_EM,IBL)  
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
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_CH, IBL)   
           ENDDO
         ENDDO
       ENDDO

 CASE ('ROH_TEND' ) 
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH, IBL)   
           ENDDO
         ENDDO
       ENDDO
       
 CASE ('ROH_TROP' ) 
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
           ENDDO
         ENDDO
       ENDDO       

 CASE ('ROH_TRNH' ) 
 ! reaction budget with OH, tropospheric NH-extra-tropics only
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              IF (YRGSGEOM_NB%GELAT(J+JSTGLO-1) > (0.1667_JPRB * RPI)) THEN 
                 ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
               ELSE
                 ZTC(J,ICASE,IBL) = 0._JPRB
             ENDIF
           ENDDO
         ENDDO
       ENDDO       
 
 CASE ('ROH_TRSH' ) 
 ! reaction budget with OH, tropospheric SH-extra-tropics only
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              IF (YRGSGEOM_NB%GELAT(J+JSTGLO-1) < (-0.1667_JPRB * RPI)) THEN 
                 ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_ROH_TROP, IBL)   
               ELSE
                 ZTC(J,ICASE,IBL) = 0._JPRB
              ENDIF
           ENDDO
         ENDDO
       ENDDO       

 CASE ('PHO_TEND' ) 
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_PH, IBL)   
           ENDDO
         ENDDO
       ENDDO

 CASE ('PHO_TROP' ) 
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_PH_TROP, IBL)   
           ENDDO
         ENDDO
       ENDDO

 CASE ('PHO_TRNH' ) 
 ! reaction budget of photolysis, tropospheric NH-extra-tropics only
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
              IF (YRGSGEOM_NB%GELAT(J+JSTGLO-1) > (0.1667_JPRB * RPI)) THEN 
                ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_PH_TROP, IBL)   
              ELSE
                ZTC(J,ICASE,IBL) = 0._JPRB
              ENDIF
            ENDDO
         ENDDO
       ENDDO
 
  CASE ('PHO_TRSH' ) 
 ! reaction budget of photolysis, tropospheric SH-extra-tropics only
 
       DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        ISTC=1
        IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,NFLEVG
           DO J=ISTC,ICEND
             IF (YRGSGEOM_NB%GELAT(J+JSTGLO-1) < (-0.1667_JPRB * RPI)) THEN 
               ZTC(J,ICASE,IBL) = SD_XA(J,ICHEM,IEXTR_PH_TROP, IBL)   
              ELSE
               ZTC(J,ICASE,IBL) = 0._JPRB
             ENDIF
           ENDDO
         ENDDO
       ENDDO   
          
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



   END SELECT  

  ENDDO ! ICASE

  CALL GPNORM1(ZTC,ICCASE,.FALSE.,PNORMS=ZTM)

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
     IF(ICHEM == 1 .AND. NSTEP == 1 ) WRITE(NULOUT,'(3a10,27a16)') ' MASSDIA ', ' NAME ', '  SIM_HOUR ',CLCASEN(1:ICCASE), &
     &    'MASS_CHG', 'RESIDUAL','MASS_CHG_r', 'RESIDUAL_r', ' SLMASS_ERR '     

     ! calculate total mass change in time step
     ZDELTA=ZTM(1,1)-ZINIMASS(ICHEM)
     ZRESIDUAL=ZDELTA
     
     ! accumulated mass fixer contribution (applied or not)
     ZCORMASS(ICHEM)=ZCORMASS(ICHEM) + SMASSCOR(ICHEM) * ZERSFC  

     ! calculate residual  (mass increase minus (accumulated) fluxes / tendencies / corrections)
     DO ICASE=1,ICCASE
       IF ( LLBDG(ICASE) )  ZRESIDUAL=ZRESIDUAL-ZTM(1,ICASE)
     ENDDO   
       
     ! IF ( .NOT. ( YCHEM(ICHEM)%LMASSFIX .AND. YCHEM(ICHEM)%LADV ) )  ZRESIDUAL = ZRESIDUAL +  ZCORMASS(ICHEM) 

     ! to avoid zero mass or strong dependance on diurnal cycle take average mass between start and nstep 
     ZSCALMASS(ICHEM)  =  ( ZSCALMASS(ICHEM)*FLOAT(NSTEP) + ZTM(1,1) ) / FLOAT(NSTEP + 1 )  
     IF ( ZSCALMASS(ICHEM)  == 0.0_JPRB)  ZSCALMASS(ICHEM) = -99999.9
     ! write to nulout 
     WRITE(NULOUT,'(2a10,f10.2,30e16.8)') 'MASSDIA1 ', CLNAME, (NSTEP*TSTEP)/3600.0_JPRB, &
      &  ZTM(1,1:ICCASE), ZDELTA, ZRESIDUAL, & 
      & 100.0_JPRB*ZDELTA / ZSCALMASS(ICHEM),100.0_JPRB*ZRESIDUAL / ZSCALMASS(ICHEM) ,ZCORMASS(ICHEM)        
    ENDIF

  ENDIF  

ENDDO ! ICHEM 

 IF (ALLOCATED(ZDELP)  ) DEALLOCATE (ZDELP)
 IF (ALLOCATED(ZPRESH) ) DEALLOCATE (ZPRESH)
 IF (ALLOCATED(ZLOCGP) ) DEALLOCATE (ZLOCGP)
 IF (ALLOCATED(ZTC) )    DEALLOCATE (ZTC)

IF (LHOOK) CALL DR_HOOK('CHEM_MASSDIA',1,ZHOOK_HANDLE)

END SUBROUTINE CHEM_MASSDIA


