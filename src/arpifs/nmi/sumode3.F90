SUBROUTINE SUMODE3(KVIMOD)

!**** *SUMODE3* - COMPUTE NORMAL MODES FOR MULTI-LEVEL MODEL

!     PURPOSE. - TO COMPUTE THE NORMAL MODES FOR A STRETCHED CO-
!     --------   ORDINATE MULTI-LEVEL MODEL ON THE SPHERE.
!              - STORING OF MATRICES OF FREQUENCIES        (EXPLICIT MODES)
!              - STORING OF "LTYPGR,LTYPDB,LTYPTD" ARRAYS  (EXPLICIT MODES)
!              - STORING OF HELP ARRAYS                    (IMPLICIT MODES)

!**   INTERFACE.
!     ----------
!        *CALL* *SUMODE3(...)*

!        EXPLICIT ARGUMENTS
!        ------------------
!                          KVIMOD : Number if vertical modes to be catered for.

!        IMPLICIT ARGUMENTS :  in YOMNMI : LTYPGR,... ; FREQ, ...
!        --------------------  in YOMDYN : (SIVP(JK),JK=1,KVIMOD)
!                              in YOMLAP : NACNO(JN),...
!                              in YOMGEM : RSTRET
!                              in YOMLUN : NSPHMO,NHOUMO,NPINMI,NFREQ2,NLTYPE
!                              in YOMCST : ROMEGA,RA,RPI
!                              in YOMGC  : RCOR0,RCOR1
!                                       RCOR0  - EXPANSION OF CORIOLIS PARAMETER
!                                       RCOR1  - EXPANSION OF CORIOLIS PARAMETER
!                        f = 2 * ROMEGA * [ RCOR0 + (SQRT(3) * RCOR1)  * RMU ]

!     METHOD.  SEE DOCUMENTATION.
!     -------

!     EXTERNALS.   SCINIM - SET UP MATRIX FOR SOLVING LIN. EQ.
!     ----------   EIGSOL - OBTAIN EIGENVALUES AND EIGENVECTORS
!                  SCORDO - ORDER FREQUENCIES AND MODES
!                  SCNORM - NORMALIZE MODES
!                  SGECO  - FACTOR A MATRIX BY GAUSSIAN ELIMINATION
!                  SGEDI  - OBTAIN INVERSE OF MATRIX

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!      P.COURTIER AND J.F. GELEYN: A GLOBAL MODEL WITH VARAIBLE
!      RESOLUTION. APPLICATION TO A SHALLOW-WATER MODEL.
!      QUA.J.ROI.MET.SOC. 1988.

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*
!        ORIGINAL : 88-05-25 (SUMODE)

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ---------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NXMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMNMIA  , ONLY : NLEX     ,LRPIMP   ,LCONMO   ,LCOIMP
USE YOMGEM   , ONLY : RSTRET

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KVIMOD 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sumode3e.intfb.h"
#include "sumode3i.intfb.h"
#include "sumode3l.intfb.h"

!     ------------------------------------------------------------------

!*       1.    PREAMBLE.
!              ---------

IF (LHOOK) CALL DR_HOOK('SUMODE3',0,ZHOOK_HANDLE)
WRITE(NULOUT,'('' DETERMINATION OF THE NORMAL MODES'')')
WRITE(NULOUT,&
 & '('' TRUNCATION T'',I3.3,'' STRETCHING C ='',F6.2)') NSMAX,RSTRET  
IF (LRPIMP) THEN
  WRITE(NULOUT,'('' EXPLICIT NMI TRUNCATION T'',I3.3,&
   & ''  CUT-OFF TOTAL WAVENUMBER '',I3.3)') NXMAX,NLEX  
ELSE
  WRITE(NULOUT,'('' EXPLICIT NMI TRUNCATION T'',I3.3)') NXMAX
ENDIF

!     ------------------------------------------------------------------

!*       2.    PERFORM COMPUTATIONS ACCORD TO SELECTED OPTIONS
!              -----------------------------------------------

IF (LCONMO) THEN
!*
!*      MATRICES AND FREQUENCIES MUST BE COMPUTED (EXPLICIT PART)

  CALL SUMODE3E(KVIMOD)
ENDIF

!*    OPTIONAL READ/WRITE OF FREQUENCIES AND 
!*    TEST IF LTYPGR OR LTYPDB OR LTYPTD ARE CHANGED

CALL SUMODE3L(KVIMOD)

!     TEST OF PARTIAL IMPLICIT SCHEME

IF (LCOIMP) THEN

!*      COMPUTE HELP ARRAYS FOR IMPLICIT NMI
!*      AND STORE THEM IN A FILE OR IN THE RPINBUF ARRAY

  CALL SUMODE3I(KVIMOD)
ENDIF

WRITE(UNIT=NULOUT,FMT='('' ********************************'',/)')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMODE3',1,ZHOOK_HANDLE)
END SUBROUTINE SUMODE3
