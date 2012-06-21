SUBROUTINE HVNMTLT(KMXVAR,CDLV,KVARL,PLAYL)

!**** *HOP* - Translate list of VNM-numbers and variable numbers

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!     Match the variable numbers of CMA with ob operator

!**   INTERFACE
!     ---------
!     *CALL* *HVNMTLT(KMXVAR,CDLV,KVARL)*
!     WHERE KMXVAR  = Dimension
!           CDLV    = Character codes of observation operators
!           KVARL   = Corresponding NVAR variable numbers
!           PLAYL   = Layer summation factors

!        HVNMTLT is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     P. Moll         99/10/15 : Put Apache and ACHMT in cy22 (for MF)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCOSJO , ONLY : NVAR_T,NVAR_Z,NVAR_U,NVAR_DZ,NVAR_H,&
                     &NVAR_PWC,NVAR_H2,NVAR_T2,NVAR_TS,NVAR_RR,NVAR_SN,&
                     &NVAR_PS,NVAR_FF,NVAR_RAD,NVAR_CC,NVAR_U10,NVAR_LH,&
                     &NVAR_TCW,NVAR_Q,NVAR_TO3,NVAR_FFF,NVAR_CLW

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KMXVAR
CHARACTER*3, INTENT(OUT) :: CDLV(KMXVAR)
INTEGER_M, INTENT(OUT) :: KVARL(KMXVAR)
REAL_B, INTENT(OUT) :: PLAYL(KMXVAR,2)

PLAYL(1:KMXVAR,1)=_ONE_
PLAYL(1:KMXVAR,2)=_ZERO_

CDLV(1:KMXVAR)='XXX'
KVARL(1:KMXVAR)=0

CDLV(1)='U'
KVARL(01)=NVAR_U

CDLV(2)='V'
KVARL(02)=NVAR_U

CDLV(3)='Z'
KVARL(03)=NVAR_Z

CDLV(4)='DZ'    ! Thickness
KVARL(04)=NVAR_DZ
PLAYL(4,1:2)=(/_ONE_,-_ONE_/)

CDLV(5)='H'
KVARL(05)=NVAR_H

CDLV(6)='PWC'   ! Total column water vapour
KVARL(06)=NVAR_PWC
PLAYL(6,1:2)=(/-_ONE_,_ONE_/)

CDLV(7)='H2'
KVARL(07)=NVAR_H2

CDLV(8)='T'
KVARL(08)=NVAR_T

CDLV(10)='T2'
KVARL(10)=NVAR_T2

CDLV(12)='TS'
KVARL(12)=NVAR_TS

CDLV(34)='RR'
KVARL(34)=NVAR_RR

CDLV(46)='SN'
KVARL(46)=NVAR_SN

CDLV(47)='PS'
KVARL(47)=NVAR_PS

CDLV(49)='FF'   ! Wind speed.
KVARL(49)=NVAR_FF

CDLV(50)='RAD'
KVARL(50)=NVAR_RAD

CDLV(52)='CC'
KVARL(52)=NVAR_CC

CDLV(56)='U10'
KVARL(56)=NVAR_U10

CDLV(57)='V10'
KVARL(57)=NVAR_U10

CDLV(58)='LH'   ! Layer RH
KVARL(58)=NVAR_LH
PLAYL(58,1:2)=(/_HALF_,_HALF_/)

CDLV(60)='TCW'
KVARL(60)=NVAR_TCW

CDLV(61)='V10'  ! Yes, V comes before U
KVARL(61)=NVAR_U10

CDLV(62)='U10'
KVARL(62)=NVAR_U10

CDLV(63)='Q'
KVARL(63)=NVAR_Q

CDLV(68)='TO3'  ! O3 thickness
KVARL(68)=NVAR_TO3
PLAYL(68,1:2)=(/-_ONE_,_ONE_/)

CDLV(69)='FFF'
KVARL(69)=NVAR_FFF

CDLV(70)='CLW'
KVARL(70)=NVAR_CLW

RETURN
END SUBROUTINE HVNMTLT
