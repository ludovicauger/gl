!OPTIONS XOPT(NOEVAL)
SUBROUTINE SUPHY2(KULOUT)

!**** *SUPHY2*   - Initialize common YOMPHY2 physics controlling
!                  constants

!     Purpose.
!     --------
!           Initialize YOMPHY2, the common that contains the parameters
!           for the control part of the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SUPHY2(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY2

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE

!     Author.
!     -------
!        J.-F. Geleyn .

!     Modifications.
!     --------------
!        Original : 90-9-1
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by J.-F. Geleyn : 93-08-19 New cloudiness diagnostics.
!        Modified by J.-F. Geleyn : 95-04-10 Anti-fibril. Girard-Delage.
!        Modified by P. Marquet   : 97-02-18 Value of VETAF=VAH/VP00+VBH.
!        Modified by J.M. Piriou  : 97-04-17 XMULAF default value.
!        Modified by E. Bazile    : 98-03-10 Introduce XMUCVPP.
!        Modified by W. Owcarz    : 2000-03-27 Set a default value for TSPHY
!        Modified by R. EL Khatib : 00-06-13 RIPBLC
!        Modified by R. EL Khatib : 00-08-21 Turbulent gusts setup
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULNAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMGEM   , ONLY : VALH     ,VBH
USE YOMDIM   , ONLY : NFLEVG
USE YOMPHY2  , ONLY : NTSHM    ,NTSML    ,XMUCVPP  ,&
                      &XMULAF   ,HCLP     ,HTCLS    ,&
                      &RIPBLC   ,&
                      &LRAFTUR  ,GZ0RAF   ,FACRAF   ,&
                      &HVCLS    ,HTSHM    ,HTSML    ,&
                      &TSPHY


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT



!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZVETAF

#include "namphy2.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values


XMULAF=-1.75_JPRB
XMUCVPP=0._JPRB
HCLP=1500._JPRB
HTCLS=2._JPRB
HVCLS=10._JPRB
HTSHM=0.450_JPRB
HTSML=0.785_JPRB
TSPHY=1._JPRB
RIPBLC=0.5_JPRB
LRAFTUR=.FALSE.
GZ0RAF=10.0_JPRB
FACRAF=15.0_JPRB

!        1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
ELSE
ENDIF


!     Remark : values for TSPHY, NTSHM/ML are calculated and not set up.

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

CALL POSNAM(NULNAM,'NAMPHY2')
READ(NULNAM,NAMPHY2)
!     ------------------------------------------------------------------

!*       3.    Compute cloud transition indexes.
!              ---------------------------------


NTSHM=0
NTSML=0
DO JLEV=1,NFLEVG
  ZVETAF=(VALH(JLEV)+VBH(JLEV)+VALH(JLEV-1)+VBH(JLEV-1))*_HALF_
  IF (ZVETAF <= HTSHM) THEN
    NTSHM=JLEV
  ENDIF
  IF (ZVETAF <= HTSML) THEN
    NTSML=JLEV
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY2 '')')
WRITE(UNIT=KULOUT,FMT='('' XMUCVPP = '',E10.4,'' XMULAF = '',E10.4 &
     &,/,'' HTCLS = '',E10.4 &
     &,'' HVCLS = '',E10.4,'' HCLP = '',E10.4,/&
     &,'' RIPBLC  = '',F8.4 &
     &,'' LRAFTUR = '',L2,'' GZ0RAF = '',E10.4,'' FACRAF = '',E10.4 &
     &,'' HTSHM = '',F8.4,'' NTSHM = '',I3,'' HTSML = '',F8.4 &
     &,'' NTSML = '',I3 &
     &)')&
 &XMUCVPP,XMULAF,&
 &HTCLS,HVCLS,HCLP,&
 &RIPBLC,&
 &LRAFTUR,GZ0RAF,FACRAF,&
 &HTSHM,NTSHM,HTSML,NTSML

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUPHY2
