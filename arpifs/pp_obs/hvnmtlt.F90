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

USE YOMCOSJO , ONLY : NVAR

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KMXVAR
CHARACTER*3, INTENT(OUT) :: CDLV(KMXVAR)
INTEGER_M, INTENT(OUT) :: KVARL(KMXVAR)
REAL_B, INTENT(OUT) :: PLAYL(KMXVAR,2)

PLAYL(1:KMXVAR,1)=_ONE_
PLAYL(1:KMXVAR,2)=_ZERO_

CDLV(1:KMXVAR)='XXX'
CDLV(1)='U'
CDLV(2)='V'
CDLV(3)='Z'
CDLV(4)='DZ'    ! Thickness
PLAYL(4,1:2)=(/_ONE_,-_ONE_/)
CDLV(5)='H'
CDLV(6)='PWC'   ! Total column water vapour
PLAYL(6,1:2)=(/-_ONE_,_ONE_/)
CDLV(7)='H2'
CDLV(8)='T'
CDLV(10)='T2'
CDLV(12)='TS'
CDLV(34)='RR'
CDLV(46)='SN'
CDLV(47)='PS'
CDLV(49)='FF'   ! Wind speed.
CDLV(50)='RAD'
CDLV(52)='CC'
CDLV(56)='U10'
CDLV(57)='V10'
CDLV(58)='LH'   ! Layer RH
PLAYL(58,1:2)=(/_HALF_,_HALF_/)
CDLV(60)='TCW'
CDLV(61)='V10'  ! Yes, V comes before U
CDLV(62)='U10'
CDLV(63)='Q'
CDLV(68)='TO3'  ! O3 thickness
PLAYL(68,1:2)=(/-_ONE_,_ONE_/)
CDLV(69)='FFF'
CDLV(70)='CLW'

KVARL(1:KMXVAR)=0
KVARL(01)=NVAR( 1)
KVARL(02)=NVAR( 1)
KVARL(03)=NVAR( 8)
KVARL(04)=NVAR( 9)
KVARL(05)=NVAR(10)
KVARL(06)=NVAR(11)
KVARL(07)=NVAR(10)
KVARL(08)=NVAR( 7)
KVARL(10)=NVAR( 7)
KVARL(12)=NVAR( 7)
KVARL(34)=NVAR(15)
KVARL(46)=NVAR(15)
KVARL(47)=NVAR(16)
KVARL(49)=NVAR( 4)
KVARL(50)=NVAR(13)
KVARL(52)=NVAR(18)
KVARL(56)=NVAR( 2)
KVARL(57)=NVAR( 2)
KVARL(58)=NVAR(10)
KVARL(60)=NVAR(17)
KVARL(61)=NVAR(20)
KVARL(62)=NVAR(20)
KVARL(63)=NVAR(19)
KVARL(68)=NVAR(24)
KVARL(69)=NVAR( 4)
KVARL(70)=NVAR(17)

RETURN
END SUBROUTINE HVNMTLT
