      SUBROUTINE GPHLUVAD(KPROMA,KSTART,KPROF
     &                 ,PUT5,PVT5
     &                 ,PLHU5,PLHV5,PWW5
     &                 ,POROGL,POROGM
     &                 ,POROGLL,POROGMM,POROGLM
     &                 ,PVORT5,PDIVT5
     &                 ,PUT5L,PVT5L
     &                 ,PALPH5,PTT5,PRRED5
     &                 ,PUT0,PVT0
     &                 ,PLHU0,PLHV0,PWW0
     &                 ,PVORT0,PDIVT0
     &                 ,PUT0L,PVT0L
     &                 ,PALPH0,PTT0,PRRED0 )

!**** *GPHLUVTL* - wind components calculation in half-levels

!     Purpose.
!     --------
!           Compute wind components in half-levels
!           for non-hydrostatic dynamics in adjoint model

!**   Interface.
!     ----------
!        *CALL* *GPHLUVAD(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!     Interpolation from full-levels using logaritmic pressure profile
!     Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store also the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Chrron,  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : November 1998
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : LVSLWBC
      USE YOMCST   , ONLY : RG


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PUT5  (KPROMA,NFLEVG), PVT5  (KPROMA,NFLEVG)
      REAL PLHU0 (KPROMA,0:NFLEVG), PLHV0 (KPROMA,0:NFLEVG)
      REAL PLHU5 (KPROMA,0:NFLEVG), PLHV5 (KPROMA,0:NFLEVG)
      REAL PWW0  (KPROMA,NFLEVG)
      REAL PWW5  (KPROMA,NFLEVG)
      REAL POROGL(KPROMA)
      REAL POROGM(KPROMA)
      REAL POROGLL(KPROMA)
      REAL POROGMM(KPROMA)
      REAL POROGLM(KPROMA)
      REAL PVORT0(KPROMA,NFLEVG)
      REAL PVORT5(KPROMA,NFLEVG)
      REAL PDIVT0(KPROMA,NFLEVG)
      REAL PDIVT5(KPROMA,NFLEVG)
      REAL PUT0L(KPROMA,NFLEVG)
      REAL PUT5L(KPROMA,NFLEVG)
      REAL PVT0L(KPROMA,NFLEVG)
      REAL PVT5L(KPROMA,NFLEVG)
      REAL PALPH0(KPROMA,NFLEVG)
      REAL PALPH5(KPROMA,NFLEVG)
      REAL PTT0(KPROMA,NFLEVG)
      REAL PTT5(KPROMA,NFLEVG)
      REAL PRRED0(KPROMA,NFLEVG)
      REAL PRRED5(KPROMA,NFLEVG)

! INTERNAL VARIABLES

      REAL ZWL1U5, ZWL1U0, ZRG2, ZDELTU5, ZDELTU0, ZDELTV5, ZDELTV0

#include "fcttrm.h"

!     ------------------------------------------------------------------

      ZWL1U0=0.
      ZDELTU0=0.
      ZDELTV0=0.
      ZRG2=RG*RG

      DO JROF=KPROF,KSTART,-1
        PLHU5(JROF,3)=(2.*PLHU5(JROF,3)+PLHU5(JROF,2))/3.
        PLHV5(JROF,3)=(2.*PLHV5(JROF,3)+PLHV5(JROF,2))/3.
        PLHU5(JROF,2)=(2.*PLHU5(JROF,1)+PLHU5(JROF,2))/3.
        PLHV5(JROF,2)=(2.*PLHV5(JROF,1)+PLHV5(JROF,2))/3.
        PLHU5(JROF,1) = PUT5(JROF,1)
        PLHV5(JROF,1) = PVT5(JROF,1)
        PLHU5(JROF,0) = PUT5(JROF,1)
        PLHV5(JROF,0) = PVT5(JROF,1)
        IF (LVSLWBC) THEN
          ZDELTU5 = ( PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)
     &                *PRRED5(JROF,NFLEVG)
     &                /( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2) )
     &             * ( 2*POROGL(JROF)*PUT5L(JROF,NFLEVG)
     &                +POROGL(JROF)*( PDIVT5(JROF,NFLEVG)
     &                 -PUT5L(JROF,NFLEVG) )
     &                +POROGM(JROF)*(PVT5L(JROF,NFLEVG)
     &                 -PVORT5(JROF,NFLEVG))
     &                +PUT5(JROF,NFLEVG)*POROGLL(JROF)
     &                +PVT5(JROF,NFLEVG)*POROGLM(JROF))
          ZDELTV5 = (PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)
     &                *PRRED5(JROF,NFLEVG)
     &                /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))
     &             * ( POROGM(JROF)*PUT5L(JROF,NFLEVG)+
     &               2*POROGM(JROF)*(PDIVT5(JROF,NFLEVG)
     &                 -PUT5L(JROF,NFLEVG))
     &                +POROGL(JROF)*PVT5L(JROF,NFLEVG)
     &                +PUT5(JROF,NFLEVG)*POROGLM(JROF)
     &                +PVT5(JROF,NFLEVG)*POROGMM(JROF))
          PLHU5(JROF,NFLEVG) = PUT5(JROF,NFLEVG) - ZDELTU5
          PLHV5(JROF,NFLEVG) = PVT5(JROF,NFLEVG) - ZDELTV5
          ZDELTV0=ZDELTV0-PLHV0(JROF,NFLEVG)
          PVT0(JROF,NFLEVG)=PVT0(JROF,NFLEVG)+PLHV0(JROF,NFLEVG)
          PLHV0(JROF,NFLEVG)=0.
          ZDELTU0=ZDELTU0-PLHU0(JROF,NFLEVG)
          PUT0(JROF,NFLEVG)=PUT0(JROF,NFLEVG)+PLHU0(JROF,NFLEVG)
          PLHU0(JROF,NFLEVG)=0.
          PALPH0(JROF,NFLEVG)=PALPH0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      ( POROGM(JROF)*PUT5L(JROF,NFLEVG)
     &        +2*POROGM(JROF)*(PDIVT5(JROF,NFLEVG)
     &        -PUT5L(JROF,NFLEVG))
     &        +POROGL(JROF)*PVT5L(JROF,NFLEVG)
     &        +PUT5(JROF,NFLEVG)*POROGLM(JROF)
     &        +PVT5(JROF,NFLEVG)*POROGMM(JROF) )*ZDELTV0
          PRRED0(JROF,NFLEVG)=PRRED0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*
     &      ( POROGM(JROF)*PUT5L(JROF,NFLEVG)
     &        +2*POROGM(JROF)*(PDIVT5(JROF,NFLEVG)
     &        -PUT5L(JROF,NFLEVG))
     &        +POROGL(JROF)*PVT5L(JROF,NFLEVG)
     &        +PUT5(JROF,NFLEVG)*POROGLM(JROF)
     &        +PVT5(JROF,NFLEVG)*POROGMM(JROF) )*ZDELTV0
          PTT0(JROF,NFLEVG)=PTT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      ( POROGM(JROF)*PUT5L(JROF,NFLEVG)
     &        +2*POROGM(JROF)*(PDIVT5(JROF,NFLEVG)
     &        -PUT5L(JROF,NFLEVG))
     &        +POROGL(JROF)*PVT5L(JROF,NFLEVG)
     &        +PUT5(JROF,NFLEVG)*POROGLM(JROF)
     &        +PVT5(JROF,NFLEVG)*POROGMM(JROF) )*ZDELTV0
          PUT0L(JROF,NFLEVG)=PUT0L(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      (POROGM(JROF)-2.*POROGM(JROF))*ZDELTV0
          PDIVT0(JROF,NFLEVG)=PDIVT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      2.*POROGM(JROF)*ZDELTV0
          PVT0L(JROF,NFLEVG)=PVT0L(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGL(JROF)*ZDELTV0
          PUT0(JROF,NFLEVG)=PUT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGLM(JROF)*ZDELTV0
          PVT0(JROF,NFLEVG)=PVT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGMM(JROF)*ZDELTV0
          ZDELTV0=0.
          PALPH0(JROF,NFLEVG)=PALPH0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      ( 2*POROGL(JROF)*PUT5L(JROF,NFLEVG)
     &      +POROGL(JROF)*(PDIVT5(JROF,NFLEVG)-PUT5L(JROF,NFLEVG))
     &      +POROGM(JROF)*(PVT5L(JROF,NFLEVG)-PVORT5(JROF,NFLEVG))
     &      +PUT5(JROF,NFLEVG)*POROGLL(JROF)
     &      +PVT5(JROF,NFLEVG)*POROGLM(JROF) )*ZDELTU0
          PRRED0(JROF,NFLEVG)=PRRED0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*
     &      ( 2*POROGL(JROF)*PUT5L(JROF,NFLEVG)
     &      +POROGL(JROF)*(PDIVT5(JROF,NFLEVG)-PUT5L(JROF,NFLEVG))
     &      +POROGM(JROF)*(PVT5L(JROF,NFLEVG)-PVORT5(JROF,NFLEVG))
     &      +PUT5(JROF,NFLEVG)*POROGLL(JROF)
     &      +PVT5(JROF,NFLEVG)*POROGLM(JROF) )*ZDELTU0
          PTT0(JROF,NFLEVG)=PTT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      ( 2*POROGL(JROF)*PUT5L(JROF,NFLEVG)
     &      +POROGL(JROF)*(PDIVT5(JROF,NFLEVG)-PUT5L(JROF,NFLEVG))
     &      +POROGM(JROF)*(PVT5L(JROF,NFLEVG)-PVORT5(JROF,NFLEVG))
     &      +PUT5(JROF,NFLEVG)*POROGLL(JROF)
     &      +PVT5(JROF,NFLEVG)*POROGLM(JROF) )*ZDELTU0
          PUT0L(JROF,NFLEVG)=PUT0L(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGL(JROF)*ZDELTU0
          PDIVT0(JROF,NFLEVG)=PDIVT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGL(JROF)*ZDELTU0
          PVT0L(JROF,NFLEVG)=PVT0L(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGM(JROF)*ZDELTU0
          PVORT0(JROF,NFLEVG)=PVORT0(JROF,NFLEVG)-
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGM(JROF)*ZDELTU0
          PUT0(JROF,NFLEVG)=PUT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGLL(JROF)*ZDELTU0
          PVT0(JROF,NFLEVG)=PVT0(JROF,NFLEVG)+
     &      1./( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) *
     &      PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*
     &      POROGLM(JROF)*ZDELTU0
          ZDELTU0=0.
        ELSE
          PLHU5(JROF,NFLEVG) = PLHU5(JROF,NFLEVG-1)
          PLHV5(JROF,NFLEVG) = PLHV5(JROF,NFLEVG-1)
          PLHV0(JROF,NFLEVG-1)=PLHV0(JROF,NFLEVG-1)+PLHV0(JROF,NFLEVG)
          PLHV0(JROF,NFLEVG)=0.
          PLHU0(JROF,NFLEVG-1)=PLHU0(JROF,NFLEVG-1)+PLHU0(JROF,NFLEVG)
          PLHU0(JROF,NFLEVG)=0.
          PLHU5(JROF,NFLEVG-1) = PUT5(JROF,NFLEVG)
          PLHV5(JROF,NFLEVG-1) = PVT5(JROF,NFLEVG)
          PVT0(JROF,NFLEVG)=PVT0(JROF,NFLEVG)+PLHV0(JROF,NFLEVG-1)
          PLHV0(JROF,NFLEVG-1)=0.
          PUT0(JROF,NFLEVG)=PUT0(JROF,NFLEVG)+PLHU0(JROF,NFLEVG-1)
          PLHU0(JROF,NFLEVG-1)=0.
          PLHU5(JROF,NFLEVG-2)=(2.*PLHU5(JROF,NFLEVG-1)+
     &                        PLHU5(JROF,NFLEVG-2))/3.
          PLHV5(JROF,NFLEVG-2)=(2.*PLHV5(JROF,NFLEVG-1)+
     &                        PLHV5(JROF,NFLEVG-2))/3.
          PLHV0(JROF,NFLEVG-1)=PLHV0(JROF,NFLEVG-1)+
     &       PLHV0(JROF,NFLEVG-2)*2./3.
          PLHV0(JROF,NFLEVG-2)=PLHV0(JROF,NFLEVG-2)/3.
          PLHU0(JROF,NFLEVG-1)=PLHU0(JROF,NFLEVG-1)+
     &       PLHU0(JROF,NFLEVG-2)*2./3.
          PLHU0(JROF,NFLEVG-2)=PLHU0(JROF,NFLEVG-2)/3.
          PLHU5(JROF,NFLEVG-3)=(2.*PLHU5(JROF,NFLEVG-3)+
     &                        PLHU5(JROF,NFLEVG-2))/3.
          PLHV5(JROF,NFLEVG-3)=(2.*PLHV5(JROF,NFLEVG-3)+
     &                        PLHV5(JROF,NFLEVG-2))/3.
          PLHU0(JROF,NFLEVG-2)=PLHU0(JROF,NFLEVG-2)+
     &       PLHU0(JROF,NFLEVG-3)/3.
          PLHU0(JROF,NFLEVG-3)=PLHU0(JROF,NFLEVG-3)*2./3.
          PLHV0(JROF,NFLEVG-2)=PLHV0(JROF,NFLEVG-2)+
     &       PLHV0(JROF,NFLEVG-3)/3.
          PLHV0(JROF,NFLEVG-3)=PLHV0(JROF,NFLEVG-3)*2./3.
        ENDIF
        PVT0(JROF,1)=PVT0(JROF,1)+PLHV0(JROF,0)
        PLHV0(JROF,0)=0.
        PUT0(JROF,1)=PUT0(JROF,1)+PLHU0(JROF,0)
        PLHU0(JROF,0)=0.
        PVT0(JROF,1)=PVT0(JROF,1)+PLHV0(JROF,1)
        PLHV0(JROF,1)=0.
        PUT0(JROF,1)=PUT0(JROF,1)+PLHU0(JROF,1)
        PLHU0(JROF,1)=0.
        PLHV0(JROF,1)=PLHV0(JROF,1)+2./3.*PLHV0(JROF,2)
        PLHV0(JROF,2)=1./3.*PLHV0(JROF,2)
        PLHU0(JROF,1)=PLHU0(JROF,1)+2./3.*PLHU0(JROF,2)
        PLHU0(JROF,2)=1./3.*PLHU0(JROF,2)
        PLHV0(JROF,2)=PLHV0(JROF,2)+1./3.*PLHV0(JROF,3)
        PLHV0(JROF,3)=2./3.*PLHV0(JROF,3)
        PLHU0(JROF,2)=PLHU0(JROF,2)+1./3.*PLHU0(JROF,3)
        PLHU0(JROF,3)=+2./3.*PLHU0(JROF,3)
      ENDDO

      DO JROF=KPROF,KSTART,-1
        DO JLEV= NFLEVG - 1,1,-1
          ZWL1U5=PWW5(JROF,JLEV)
          PLHU5(JROF,JLEV) = ZWL1U5*PUT5(JROF,JLEV)+(1.-ZWL1U5)
     &                  *PUT5(JROF,JLEV+1)
          PLHV5(JROF,JLEV) = ZWL1U5*PVT5(JROF,JLEV)+(1.-ZWL1U5)
     &                  *PVT5(JROF,JLEV+1)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+
     &       ZWL1U5*PLHV0(JROF,JLEV)
          ZWL1U0=ZWL1U0+(PVT5(JROF,JLEV)-PVT5(JROF,JLEV+1))
     &       *PLHV0(JROF,JLEV)
          PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)+(1.-ZWL1U5)*
     &       PLHV0(JROF,JLEV)
          PLHV0(JROF,JLEV)=0.
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+
     &       ZWL1U5*PLHU0(JROF,JLEV)
          ZWL1U0=ZWL1U0+(PUT5(JROF,JLEV)-PUT5(JROF,JLEV+1))
     &       *PLHU0(JROF,JLEV)
          PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)+(1.-ZWL1U5)*
     &       PLHU0(JROF,JLEV)
          PLHU0(JROF,JLEV)=0.
          PWW0(JROF,JLEV)=PWW0(JROF,JLEV)+ZWL1U0
          ZWL1U0=0.
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE GPHLUVAD
