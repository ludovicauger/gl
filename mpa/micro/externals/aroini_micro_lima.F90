!     ######spl
SUBROUTINE AROINI_MICRO_LIMA(KULOUT,PTSTEP,LDWARM,CMICRO,KSPLITR,KSPLITG,CCSEDIM,LDCRIAUTI,&
              PCRIAUTI,PT0CRIAUTI,PCRIAUTC)

USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!**** *INI_MICRO*   - Initialize common meso_NH MODD_ used in microphysics for AROME

!     Purpose.
!     --------
!           Initialize 
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM and MODD_PARAM_ICE  
!           parameters used in AROME microphysics 

!**   Interface.
!     ----------
!        *CALL* *INI_MICRO (KULOUT,KSTEP,KSPLITR)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output
!        PTSTEP  : Time step
!        KSPLITR : Number of small time step interation for rain sedimentation 
!        LDWARM : value assigned to LWARM       

!        Implicit arguments :
!        --------------------
!        

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME 

!     Author.
!     -------
!        Y. Seity 

!     Modifications.
!     --------------
!        Original : 03-12-12
!        05-08-25 Kovacic  added LDWARM
!     ------------------------------------------------------------------

USE YOMLUN   , ONLY : NULNAM

USE MODD_NSV
USE MODD_LIMA_PRECIP_SCAVENGING_n
USE MODD_PARAM_LIMA_COLD
USE MODD_PARAM_LIMA
USE MODD_PARAM_LIMA_MIXED
USE MODD_PARAM_LIMA_WARM
 
USE MODI_INI_LIMA
USE MODI_INIT_AEROSOL_PROPERTIES

USE MODD_LUNIT, ONLY : ILUOUT

IMPLICIT NONE
! -----------------------------------------------------------------------
!     DUMMY INTEGER SCALARS
INTEGER, INTENT (IN) :: KULOUT
REAL, INTENT (IN) :: PTSTEP
LOGICAL, INTENT (IN) :: LDWARM
CHARACTER(4), INTENT (IN) :: CMICRO 
CHARACTER(4), INTENT (IN) :: CCSEDIM
INTEGER, INTENT (OUT) :: KSPLITR
INTEGER, INTENT (OUT) :: KSPLITG
LOGICAL, INTENT (IN) :: LDCRIAUTI
REAL, INTENT (IN) :: PCRIAUTI
REAL, INTENT (IN) :: PT0CRIAUTI
REAL, INTENT (IN) :: PCRIAUTC
!-----------------------------------------------------------------------
!    LOCAL VARIABLES
REAL :: ZCRI0, ZTCRI0   
INTEGER :: ISV 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! -----------------------------------------------------------------------
!
#include "namlima.nam.h"
#include "posnam.intfb.h"
!
! -----------------------------------------------------------------------

ILUOUT = KULOUT


! -----------------------------------------------------------------------
! lecture Valeurs par défaut pour les paramètres de la namelist LIMA
LPTSPLIT           = .FALSE.
LFEEDBACKT         = .TRUE.
NMAXITER           = 5
XMRSTEP            = 0.0001
XTSTEP_TS          = 0.
!
LCOLD              = .TRUE.
LNUCL              = .TRUE.
LSEDI              = .FALSE.
LSNOW              = .TRUE.
LHAIL              = .FALSE.
LHHONI             = .FALSE.
LMEYERS            = .FALSE.
NMOD_IFN           = 1
XIFN_CONC(1)       = 1000
LIFN_HOM           = .TRUE.
CIFN_SPECIES       = 'PHILLIPS'
CINT_MIXING        = ''
NMOD_IMM           = 0
NIND_SPECIE        = 1
CPRISTINE_ICE_LIMA = 'PLAT'
CHEVRIMED_ICE_LIMA = 'GRAU'
XALPHAI            = 0.
XNUI               = 0.
XALPHAS            = 0.
XNUS               = 0.
XALPHAG            = 0.
XNUG               = 0.
XFACTNUC_DEP       = 1.
XFACTNUC_CON       = 1.
NPHILLIPS          = 8
!
LWARM              = .TRUE.
LACTI              = .TRUE.
LRAIN              = .TRUE.
LSEDC              = .FALSE.
LACTIT             = .FALSE.
LBOUND             = .FALSE.
NMOD_CCN           = 1
XCCN_CONC(1)       = 350.
LCCN_HOM           = .TRUE.
CCCN_MODES         = ''
HINI_CCN           = 'XXX'
HTYPE_CCN          = 'X'
XALPHAC            = 3.
XNUC               = 1.
XALPHAR            = 1.
XNUR               = 2.
XFSOLUB_CCN        = 1.
XACTEMP_CCN        = 280.
XAERDIFF           = 0.
XAERHEIGHT         = 2000.
LSCAV              = .FALSE.
LAERO_MASS         = .FALSE.
! -----------------------------------------------------------------------
! lecture de la namelist LIMA
  CALL POSNAM(NULNAM,'NAMLIMA')
  READ(NULNAM,NAMLIMA)
! -----------------------------------------------------------------------
! initialisation des NSV
  ISV = 1

  NSV_LIMA_BEG = ISV
  IF (LWARM) THEN
! Nc
     NSV_LIMA_NC = ISV
     ISV = ISV+1
! Nr
     IF (LRAIN) THEN
        NSV_LIMA_NR = ISV
        ISV = ISV+1
     END IF
  END IF ! LWARM
! CCN
  IF (NMOD_CCN .GT. 0) THEN
     NSV_LIMA_CCN_FREE = ISV
     ISV = ISV + NMOD_CCN
     NSV_LIMA_CCN_ACTI = ISV
     ISV = ISV + NMOD_CCN
  END IF
! Scavenging
  IF (LSCAV .AND. LAERO_MASS) THEN
     NSV_LIMA_SCAVMASS = ISV
     ISV = ISV+1
  END IF ! LSCAV
! 
  IF (LCOLD) THEN
! Ni
     NSV_LIMA_NI = ISV
     ISV = ISV+1
  END IF ! LCOLD
! IFN
  IF (NMOD_IFN .GT. 0) THEN
     NSV_LIMA_IFN_FREE = ISV
     ISV = ISV + NMOD_IFN
     NSV_LIMA_IFN_NUCL = ISV
     ISV = ISV + NMOD_IFN
  END IF
! IMM
  IF (NMOD_IMM .GT. 0) THEN
     NSV_LIMA_IMM_NUCL = ISV
     ISV = ISV + MAX(1,NMOD_IMM)
  END IF
! Homogeneous freezing of CCN
  IF (LCOLD .AND. LHHONI) THEN
     NSV_LIMA_HOM_HAZE = ISV
     ISV = ISV + 1
  END IF
! End and total variables
  ISV = ISV - 1
  NSV_LIMA_END = ISV
  NSV_LIMA = NSV_LIMA_END - NSV_LIMA_BEG + 1

NSV=NSV_LIMA

! -----------------------------------------------------------------------
! initialisation de LIMA
CALL INIT_AEROSOL_PROPERTIES
! PDZMIN = 20 comme dans l'appel à INI_RAIN_ICE !
CALL INI_LIMA(PTSTEP, 20., KSPLITR, KSPLITG)




RETURN
END SUBROUTINE AROINI_MICRO_LIMA
