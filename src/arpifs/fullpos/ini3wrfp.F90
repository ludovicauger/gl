SUBROUTINE INI3WRFP(KDATEF)

!**** *INI3WRFP*  - PREPARE TO OPEN A SET OF FILES ARPEGE/ALADIN FOR
!                   POST-PROCESSING PURPOSE

!     PURPOSE.
!     --------
!           To compute the variables needed before opening files for 
!           post-processing purpose

!**   INTERFACE.
!     ----------
!       *CALL* *INI3WRFP(CDFPFN,KFPCT0)*

!        EXPLICIT ARGUMENTS
!        --------------------
!            KDATEF : date for post-processing (FA format)

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        ORIGINAL : 98-12-31  from wrhfpsm/dm

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 04-08-10 Use an explicit granularity factor
!    P. Marguinaud: 27-05-10 One output file per NSTROUT proc (NDISTIO(1)==1)
!    P. Marguinaud: 26-04-12 Handle minutes in file name
!    R. El Khatib : 10-Aug-2012 Replace cfpfmt
!    P. Marguinaud: 11-Sep-2012 Fix uninitalized variable
!    P. Marguinaud: 10-Oct-2013 Make all arguments optional
!    K. Yessad (July 2014): Move some variables.
!    R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!    P. Marguinaud: 10-Oct-2014 Use GET_CLINC
!    R. El Khatib 25-Feb-2015 move support for LUN into getfplun
!    R. El Khatib 08-Mar-2016 move support for filename into sufpofname
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMFPC   , ONLY : L_READ_MODEL_DATE
USE YOMCT0   , ONLY : N3DINI, NCONF
USE YOMXFU   , ONLY : YRXFU, JPFUXT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),  INTENT(OUT) :: KDATEF (:)

!     ------------------------------------------------------------------


!     CLINC  : output filename increment

INTEGER(KIND=JPIM) :: IDTIME

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suppdate.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INI3WRFP',0,ZHOOK_HANDLE)
ASSOCIATE(LXFU=>YRXFU%LXFU, N1RAZ=>YRXFU%N1RAZ, NFRRAZ=>YRXFU%NFRRAZ)
!     ------------------------------------------------------------------


IF (L_READ_MODEL_DATE) THEN
  IDTIME=0
ELSEIF (NCONF == 903) THEN 
  IDTIME=2
ELSE
  IDTIME=1-N3DINI
ENDIF

IF (LXFU) THEN
  CALL SUPPDATE(IDTIME,KEVENTTS=YRXFU%NRAZTS,KDIME=JPFUXT,&
              & KFREVENT=NFRRAZ,K1EVENT=N1RAZ,KPPDATE=KDATEF)
ELSE
  CALL SUPPDATE(KDTIME=IDTIME,KDIME=1,KPPDATE=KDATEF)
ENDIF


!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('INI3WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI3WRFP
