SUBROUTINE SUFGLIM

!**** SUBROUTINE SUFGLIM - SETUP THE FIRST GUESS ERRORS FLAG LIMITS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    METHOD
!     ------

!        FIRST GUESS ERRORS FLAG LIMITS ARE DEFINED

!*    INTERFACE
!     ---------

!     ***CALL*SUFGLIM

!*    EXTERNALS
!     ---------

!        SUFGLIM IS CALLED BY SUBROUTINE SCREEN

!**   MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning 
!      04-06-26 C. Payan       - fix RSCATLI with SST for MF
!      05-05    C. Payan       - use of NICESEAMASK for fixing RSCATLI
!      06-11-25 Hans Hersbach  - Add ASCAT
!      07-02-21 Hans Hersbach  - Reintroduce additional check on sea-ice for scat
!      10-04    C.Payan : 36t2 ice-sea QC now handled in blacklist, RSCATLI, RSCACLI no longer used
!      K. Yessad (Jan 2010): remove useless variables.
!      G. De Chiara (Nov 2011)  - Add OSCAT, backphased on 38t1_op by CP (under LECWMF key)
!                     Tuning by namelist NAMTHLIM added
!      C.Payan 2014-12 : base 40_op2, HSCAT and RSCAT added
<<<<<<< HEAD
!      C.Payan 2017-07 : base 43t2, SSCAT added
=======
!      C.Payan / G. De Chiara Sep 2017 : SSCAT added, based on 43R3
!      G. De Chiara Apr 2018 : HY-2B, CFOSAT, FY-3E scatterometers added 
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMFGLIM , ONLY : RAVRWS   ,RDF060   ,RDF090   ,RDF120
USE YOMRPLIM , ONLY : RH300    ,RH800    ,RH1700   ,RH2300   ,&
 & RH3700   ,RP500    ,RP700    ,RP850    ,RP1000  
<<<<<<< HEAD
USE YOMTHLIM , ONLY : RSCAWLI  ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS ,RREDTSL,&
 & RSHIDIS  ,RSCAFAC  ,NSCATWVC ,NASCAWVC  ,NSCAMIN  ,&
 & RSCATDIS ,RASCADIS ,NNSCAWVC ,RNSCADIS ,NQSCAWVC ,RQSCADIS ,NOSCAWVC ,ROSCADIS ,&
 & NHSCAWVC ,RHSCADIS ,NRSCAWVC ,RRSCADIS ,NSSCAWVC, RSSCADIS 

=======
USE YOMTHLIM , ONLY : RSCAWLI  ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS,RSCAWLF,RSCAWLW, &
 & RREDTSL  ,RSHIDIS  ,&
 & RSCAFAC  ,NSCATWVC ,NASCAWVC  ,NSCAMIN  ,&
 & RSCATDIS ,RASCADIS ,NNSCAWVC ,RNSCADIS ,NQSCAWVC ,RQSCADIS ,NOSCAWVC ,ROSCADIS ,&
 & NHSCAWVC ,RHSCADIS ,NRSCAWVC ,RRSCADIS ,NSSCAWVC ,RSSCADIS , &
 & NFSCAWVC ,RFSCADIS ,NWSCAWVC ,RWSCADIS
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
! Namelist
!     ------------------------------------------------------------------
<<<<<<< HEAD
NAMELIST /NAMTHLIM/ RSCAWLI ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS,NASCAWVC
=======
NAMELIST /NAMTHLIM/ RSCAWLI ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS, RSCAWLF ,RSCAWLW
>>>>>>> mf-CY46T1_bf.02

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFGLIM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.       FLAG LIMITS FOR FIRST GUESS CHECKS
!                 ----------------------------------

!*          1.1   WIND DIRECTION CHECK LIMITS

RAVRWS =  15._JPRB
RDF060 =  60._JPRB
RDF090 =  90._JPRB
RDF120 = 120._JPRB
!*
!     ------------------------------------------------------------------

!        2.       PRESSURE LIMITS FOR REPORTING PRACTICE CHECK
!                 --------------------------------------------
!*
!           2.1   PRESSURE LIMITS FOR SYNOP/TEMP/PILOT (IN PA)

RP500  =  50000._JPRB
RP700  =  70000._JPRB
RP850  =  85000._JPRB
RP1000 = 100000._JPRB
!*
!           2.2   HEIGHT LIMITS FOR SYNOP/TEMP/PILOT (IN M)

RH300  =    300._JPRB
RH800  =    800._JPRB
RH1700 =   1700._JPRB
RH2300 =   2300._JPRB
RH3700 =   3700._JPRB

!     ------------------------------------------------------------------

!*       3.       LIMITS FOR DATA THINNING
!                 ------------------------

!*          3.1  TEMP/SYNOP MASS DATA REDUNDANCY REJ. LIMIT (IN PA)

RREDTSL = 5000._JPRB

!*          3.2  SHIP/DRIBU DISTANCE LIMIT (IN M) (= ONE DEGREE AT EQ.)

RSHIDIS = 111000._JPRB

!     ------------------------------------------------------------------

!*       4.       VARIOUS LIMITS FOR SCAT SURFACE WIND DATA
!                 ------------------------

!*          4.1   SPEED LIMIT FOR USE OF SCATT. WIND (IN M/S)

RSCAWLI = 35._JPRB
RSCAWLO = 25._JPRB !may also be changed by namelist (NAMTHLIM)
RSCAWLH = 25._JPRB !may also be changed by namelist (NAMTHLIM)
RSCAWLR = 25._JPRB !may also be changed by namelist (NAMTHLIM)
RSCAWLS = 25._JPRB !may also be changed by namelist (NAMTHLIM)
<<<<<<< HEAD

!*          4.1.2   LIMIT FOR ASCAT AVERAGE MLE

NASCAWVC    = 42

!        3.1.3      READ NAMELIST NAMTHLIM
!                 ----------------------
WRITE(NULOUT,'('' READ NAMELIST NAMTHLIM'')')
CALL FLUSH(NULOUT)
CALL POSNAM(NULNAM,'NAMTHLIM')
READ(NULNAM,NAMTHLIM)
WRITE(NULOUT,'('' NAMELIST NAMTHLIM READ'')')
CALL FLUSH(NULOUT)
WRITE(NULOUT,&
 & '('' RSCAWLI ='',F6.2,'' RSCAWLO ='',F6.2)') RSCAWLI ,RSCAWLO
WRITE(NULOUT,&
 & '('' NASCAWVC ='',I5)') NASCAWVC
!     ------------------------------------------------------------------

=======
RSCAWLF = 25._JPRB !may also be changed by namelist (NAMTHLIM)
RSCAWLW = 25._JPRB !may also be changed by namelist (NAMTHLIM)
>>>>>>> mf-CY46T1_bf.02

!*          4.2   SEA ICE CONCENTRATION LIMIT FOR USE OF SCATT. WIND

!now handled in blacklist

!*          4.3   LIMIT FOR SCATT AVERAGE DISTANCE TO THE CONE

RSCAFAC     = 1.5_JPRB

NSCATWVC    = 19
ALLOCATE(RSCATDIS(NSCATWVC))
WRITE(NULOUT,9990) 'RSCATDIS  ',SIZE(RSCATDIS  ),SHAPE(RSCATDIS  )

NSCAMIN     = 100
RSCATDIS( 1) = 0.53_JPRB
RSCATDIS( 2) = 0.55_JPRB
RSCATDIS( 3) = 0.53_JPRB
RSCATDIS( 4) = 0.54_JPRB
RSCATDIS( 5) = 0.56_JPRB
RSCATDIS( 6) = 0.59_JPRB
RSCATDIS( 7) = 0.63_JPRB
RSCATDIS( 8) = 0.68_JPRB
RSCATDIS( 9) = 0.75_JPRB
RSCATDIS(10) = 0.83_JPRB
RSCATDIS(11) = 0.92_JPRB
RSCATDIS(12) = 0.99_JPRB
RSCATDIS(13) = 1.07_JPRB
RSCATDIS(14) = 1.17_JPRB
RSCATDIS(15) = 1.25_JPRB
RSCATDIS(16) = 1.33_JPRB
RSCATDIS(17) = 1.42_JPRB
RSCATDIS(18) = 1.52_JPRB
RSCATDIS(19) = 1.64_JPRB

!*          4.4   LIMIT FOR ASCAT AVERAGE MLE

ALLOCATE(RASCADIS(NASCAWVC))
WRITE(NULOUT,9990) 'RASCADIS ',SIZE(RASCADIS ),SHAPE(RASCADIS )

RASCADIS( :)  = 50.0_JPRB

RASCADIS( 1)  = 3.00_JPRB
RASCADIS( 5)  = 2.40_JPRB
RASCADIS( 9)  = 1.77_JPRB
RASCADIS(13)  = 1.64_JPRB
RASCADIS(17)  = 1.27_JPRB
RASCADIS(21)  = 0.95_JPRB

RASCADIS(22)  = 0.95_JPRB
RASCADIS(26)  = 1.22_JPRB
RASCADIS(30)  = 1.44_JPRB
RASCADIS(34)  = 1.85_JPRB
RASCADIS(38)  = 2.90_JPRB
RASCADIS(42)  = 3.00_JPRB


!*          4.5   LIMIT FOR NSCAT AVERAGE MLE

NNSCAWVC    = 24
ALLOCATE(RNSCADIS(NNSCAWVC))
WRITE(NULOUT,9990) 'RNSCADIS ',SIZE(RNSCADIS ),SHAPE(RNSCADIS )

RNSCADIS(:)  = 50.0_JPRB

!*          4.6   LIMIT FOR QSCAT AVERAGE MLE

NQSCAWVC    = 38
ALLOCATE(RQSCADIS(NQSCAWVC))
WRITE(NULOUT,9990) 'RQSCMLE  ',SIZE(RQSCADIS ),SHAPE(RQSCADIS )

RQSCADIS(:) = 50.0_JPRB

!*          4.7   LIMIT FOR OCEANSAT-2 AVERAGE MLE

NOSCAWVC    = 36
ALLOCATE(ROSCADIS(NOSCAWVC))
WRITE(NULOUT,9990) 'RISCMLE  ',SIZE(ROSCADIS ),SHAPE(ROSCADIS )

ROSCADIS(:) = 50.0_JPRB

!*          4.8   LIMIT FOR HSCAT (HY-2A) AVERAGE MLE

NHSCAWVC    = 38
ALLOCATE(RHSCADIS(NHSCAWVC))
WRITE(NULOUT,9990) 'RHSCMLE  ',SIZE(RHSCADIS ),SHAPE(RHSCADIS )

RHSCADIS(:) = 50.0_JPRB

!*          4.9   LIMIT FOR RAPIDSCAT (ISS) AVERAGE MLE

NRSCAWVC    = 21
ALLOCATE(RRSCADIS(NRSCAWVC))
WRITE(NULOUT,9990) 'RRSCMLE  ',SIZE(RRSCADIS ),SHAPE(RRSCADIS )

RRSCADIS(:) = 50.0_JPRB

!*          4.10   LIMIT FOR OSCAT (SCATSAT-1) AVERAGE MLE

NSSCAWVC    = 38
ALLOCATE(RSSCADIS(NSSCAWVC))
WRITE(NULOUT,9990) 'RRSCMLE  ',SIZE(RSSCADIS ),SHAPE(RSSCADIS )
<<<<<<< HEAD

RSSCADIS(:) = 50.0_JPRB
=======

RSSCADIS(:) = 50.0_JPRB

!*          4.11   LIMIT FOR RFSCAT (CFOSAT) AVERAGE MLE

NFSCAWVC    = 38
ALLOCATE(RFSCADIS(NFSCAWVC))
WRITE(NULOUT,9990) 'RRSCMLE  ',SIZE(RFSCADIS ),SHAPE(RFSCADIS )

RFSCADIS(:) = 50.0_JPRB
 
!*          4.12   LIMIT FOR WindRAD (FY-3E) AVERAGE MLE

NWSCAWVC    = 38
ALLOCATE(RWSCADIS(NWSCAWVC))
WRITE(NULOUT,9990) 'RRSCMLE  ',SIZE(RWSCADIS ),SHAPE(RWSCADIS )

RWSCADIS(:) = 50.0_JPRB
>>>>>>> mf-CY46T1_bf.02

!     ------------------------------------------------------------------

!        5.       READ NAMELIST NAMTHLIM
!                 ----------------------
WRITE(NULOUT,'('' READ NAMELIST NAMTHLIM'')')
CALL FLUSH(NULOUT)
CALL POSNAM(NULNAM,'NAMTHLIM')
READ(NULNAM,NAMTHLIM)
WRITE(NULOUT,'('' NAMELIST NAMTHLIM READ'')')
CALL FLUSH(NULOUT)
WRITE(NULOUT,&
<<<<<<< HEAD
 & '('' RSCAWLI ='',F6.2,'' RSCAWLO ='',F6.2,'' RSCAWLH ='',F6.2,'' RSCAWLR ='',F6.2,'' RSCAWLS ='',F6.2)')&
 & RSCAWLI ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS
=======
 & '('' RSCAWLI ='',F6.2,'' RSCAWLO ='',F6.2,'' RSCAWLH ='',F6.2,'' RSCAWLR ='',F6.2,'' RSCAWLS ='',F6.2,&
 &  '' RSCAWLF ='',F6.2,'' RSCAWLW ='',F6.2)')&
 &  RSCAWLI ,RSCAWLO ,RSCAWLH ,RSCAWLR ,RSCAWLS,RSCAWLF ,RSCAWLW
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
WRITE(NULOUT,'('' *** FIRST GUESS ERROR LIMITS ARE SET '')')
WRITE(NULOUT,'('' '')')

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFGLIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUFGLIM

