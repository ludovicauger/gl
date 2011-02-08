SUBROUTINE SUECT0(KULOUT)

!**** *SUECT0*   - Routine to initialize level 0 control common
!                  for ALADIN, called after SUCT0
!     Purpose.
!     --------
!           Initialize level 0 control commons
!**   Interface.
!     ----------
!        *CALL* *SUECT0(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YEMCT0

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation

!     Author.
!     -------
!        V. Ducrocq  *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-03
!        G. Radnoti 94-02-09 new coupling option
!        Modified : 95-05-30  F90
!        Modified : 97-01-02 by P. Le Moigne: setup of NGRSP (level of
!                   packing for history files)
!        Modified : 97-05-09 D. Dvorak: quadratic interpolation of LBC
!        Modified : 98-11-20 C. Fischer: coupling in TL/AD models
!        Modified : 99-03-17 C. Fischer: initialize switch lwrelsg
!        Modified : 00-04-05 C. Soci: read/write lsg, remove lwrelsg 
!        Modified : 00-10-24 M. Szczech: remove leiols
!        Modified : 02-03-22 M. Jerczynski: removal of NGRSP
!        R. El Khatib : 01-08-07 Pruning options
!        O.Spaniel    : 03-04-15 cleaning - syntax expression
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C. Fischer : 04-10-20  Add leqlimsat key (saturation bounds in e001)
!        R. Brozkova: 05-07-15  Add key for coupling of X term (NH)
!        R. Radu    : 07-07-04  Optional spectral coupling 
!        K. Yessad (Jan 2010): remove useless variables.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NCONF    ,LNHDYN
USE YEMCT0   , ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
 & NBICPD   ,NBICVD   ,NBICNHX ,NECRIPL  ,LQCPL    ,NECOAD   ,NECOTL   ,&
 & LE0COTA  ,LEREADINI,JPLSGT  ,NFRLSG   ,NLSGTS   ,N1LSG    ,&
 & LRDLSG  ,LEQLIMSAT,LESPCPL,L_ZERO_EZONE,L_GPQ_BDIFF
USE YOMDYNA  , ONLY : NVDVAR, LGWADV
USE YEMSPCPL , ONLY : NEK0     ,NEK1     ,NEFRSPCPL,NEN1     ,NEN2     ,&
 & SPNUDVOR ,SPNUDDIV ,SPNUDT  ,SPNUDQ   ,SPNUDSP

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!      ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!      ----------------------------------------------------------------

#include "nemct0.h"
#include "nemspcpl.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUECT0',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       2.    SET DEFAULT VALUES.
!              -------------------

NBICOU = 1
NBICOT = 1
NBICOQ = 1
NBICOP = 1
NBICPD = 0
NBICVD = 0
NBICNHX= 0
NECRIPL= 1
LQCPL  = .FALSE.

NECOAD = 0
NECOTL = 0
LE0COTA = .FALSE.
LEREADINI = .TRUE.
LRDLSG = .FALSE.
N1LSG  = 0
NFRLSG = 1
DO J=0,JPLSGT
  NLSGTS(J)=0
ENDDO

LESPCPL=.FALSE.
NEK0=0
NEK1=0
NEFRSPCPL=1
NEN1=0
NEN2=0
SPNUDVOR=0._JPRB
SPNUDDIV=0._JPRB
SPNUDT=0._JPRB
SPNUDQ=0._JPRB
SPNUDSP=0._JPRB

IF (LNHDYN) THEN
  NBICPD = 1
  NBICVD = 1
  IF(NVDVAR == 4 .AND. .NOT.LGWADV) THEN
    NBICNHX = 1
  ENDIF
ENDIF

LEQLIMSAT = .FALSE.

! Generation of forecast differences for background error sampling
L_ZERO_EZONE=.FALSE.
L_GPQ_BDIFF=.FALSE.

!      ----------------------------------------------------------------

!*       3.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NEMCT0')
READ(NULNAM,NEMCT0)
IF (LESPCPL) THEN
  CALL POSNAM(NULNAM,'NEMSPCPL')
  READ(NULNAM,NEMSPCPL)
ENDIF
!      -----------------------------------------------------------

!*       4.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YEMCT0 '')')
WRITE(KULOUT,*) ' == COUPLING SWITCHES == '
WRITE(KULOUT,*) ' NBICOU = ',NBICOU,' NBICOT = ',NBICOT,&
 & ' NBICOQ = ',NBICOQ,' NBICOP = ',NBICOP  
WRITE(KULOUT,*) ' NBICPD = ',NBICPD,' NBICVD = ',NBICVD,&
 & ' NBICNHX = ',NBICNHX,' LQCPL = ',LQCPL
IF (NECRIPL /= 0.AND.NECRIPL /= 1.AND.NECRIPL /= 2) THEN
  WRITE(KULOUT,*) ' WRONG COUPLING OPTION ***NECRIPL***'
  CALL ABOR1 ('SUECT0: ABOR1 CALLED')
ENDIF
IF ((LQCPL).AND.NCONF == 701) THEN
  WRITE(KULOUT,*) 'LQCPL=.T. NOT PREPARED FOR NCONF=701'
  CALL ABOR1('SUECT0 : LQCPL=.T. NOT PREPARED FOR NCONF=701')
ENDIF
WRITE(UNIT=KULOUT,FMT='('' NECRIPL = '',I2)') NECRIPL
WRITE(KULOUT,*) ' == COUPLING SWITCHES IN TL/AD MODELS == '
WRITE(KULOUT,*) ' NECOAD = ',NECOAD,' NECOTL = ',NECOTL,&
 & ' LE0COTA = ',LE0COTA  
WRITE(UNIT=KULOUT,FMT='('' NFRLSG = '',I2,'' N1LSG = '',I2)') NFRLSG,N1LSG
WRITE(KULOUT,*) ' NLSGTS =  ',NLSGTS(0),(NLSGTS(J),J=1,ABS(NLSGTS(0)))
WRITE(UNIT=KULOUT,FMT='('' LRDLSG = '',L2)') LRDLSG
WRITE(UNIT=KULOUT,FMT='('' LEQLIMSAT = '',L2)') LEQLIMSAT
WRITE(KULOUT,*) 'LESPCPL = ',LESPCPL
WRITE(KULOUT,*) ' NEK0 = ',NEK0,' NEK1 = ',NEK1,&
&' NEFRSPCPL = ',NEFRSPCPL,' NEN1 = ',NEN1,' NEN2 = ',NEN2
WRITE(UNIT=KULOUT, FMT='(& 
&'' SPNUDVOR = '',E11.4,'' SPNUDDIV = '',E11.4,'' SPNUDT = '',E11.4,& 
&'' SPNUDQ = '',E11.4,'' SPNUDSP = '',E11.4&
&)') SPNUDVOR, SPNUDDIV,SPNUDT,SPNUDQ,SPNUDSP
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECT0',1,ZHOOK_HANDLE)
END SUBROUTINE SUECT0
