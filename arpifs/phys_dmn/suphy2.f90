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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMGEM   , ONLY : VALH     ,VBH
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMPHY2  , ONLY : NTSHM    ,NTSML    ,XMUCVPP  ,
     &                      XMULAF   ,HCLP     ,HTCLS    ,
     &                      HVCLS    ,HTSHM    ,HTSML

      IMPLICIT LOGICAL(L)
#include "namphy2.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values


      XMULAF=-1.75
      XMUCVPP=0.
      HCLP=1500.
      HTCLS=2.
      HVCLS=10.
      HTSHM=0.450
      HTSML=0.785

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
        ZVETAF=(VALH(JLEV)+VBH(JLEV)+VALH(JLEV-1)+VBH(JLEV-1))*0.5
        IF (ZVETAF.LE.HTSHM) THEN
          NTSHM=JLEV
        ENDIF
        IF (ZVETAF.LE.HTSML) THEN
          NTSML=JLEV
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY2 '')')
      WRITE(UNIT=KULOUT,FMT='('' XMUCVPP = '',E10.4,'' XMULAF = '',E10.4
     &     ,/,'' HTCLS = '',E10.4
     &     ,'' HVCLS = '',E10.4,'' HCLP = '',E10.4,/
     &     ,'' HTSHM = '',F8.4,'' NTSHM = '',I3,'' HTSML = '',F8.4
     &     ,'' NTSML = '',I3
     &     )')
     & XMUCVPP,XMULAF,
     & HTCLS,HVCLS,HCLP,
     & HTSHM,NTSHM,HTSML,NTSML

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHY2
