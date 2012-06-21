SUBROUTINE LAIDLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,LDVECADIN &
                 &,PDLAT,PDLO,PDLAT5,PDLO5,KL0 &
                 &,KINC,PZINC,KDIM,PXSL,PXSL5,PXF,PXF5)

USE YOMSLREP, ONLY : LSLADREP
#ifdef DOC
!**** *LAIDLITLAD - semi-LAgrangian scheme:   (adjoint version)
!                 Bilinear horizontal interpolations for one variable.
!     N.B.: Not to be confused with LAIDLIAD, which is used when the
!     interpolation point is NOT a function of the control variable!

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,LDVECADIN
!                      ,PDLAT,PDLO,PDLAT5,PDLO5,KL0
!                      ,KINC,PZINC,KDIM,PXSL,PXSL5,PXF,PXF5)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KFLD    - field offset in semi-lagrangian buffer.
!          KSEP    - vertical separation for updates.
!          KMAP    - mapping array for bit reproducibility
!          PSIGN   - sign (+ or -) to be applied to point (symmetric/
!                    antisymmetric properties at polar latitudes)
!          LDVECADIN - switch for scalar adjoint interpolation
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          KDIM    - first dimension of KINC and PZINC
!          PXF     - interpolated variable.
! ----------------------- trajectory variables ---------------------------
!          PDLAT5  - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PXSL5   - semi-lagrangian variable.
! ------------------------------------------------------------------------

!        OUTPUT:
!          KINC    - addresses for increments.
!          PZINC   - increments (saved for later).
!          PXF5    - interpolated variable (TRAJECTORY).

!        INPUT/OUTPUT:
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PXSL    - semi-lagrangian variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD, LARCIN2AD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 98/10/15.
!      Modified 99-11-16 by C. Temperton: correct vectorization!      
!      Modified 00-02-04 by C. Temperton: KINC array transposed.
!      Modified 00-02-09 by C. Temperton: KSEP introduced.     
!      Modified 00-02-17 by C. Temperton: more optimization....
!      Modified 00-07-11 by G. Mozdzynski: bit reproducibility support
!      Modified 01-02-27 by C. Temperton: LVECADIN option.
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN)  :: KPROMA
INTEGER_M,INTENT(IN)  :: KPROMB
INTEGER_M,INTENT(IN)  :: KSTART
INTEGER_M,INTENT(IN)  :: KPROF
INTEGER_M,INTENT(IN)  :: KFLEV
INTEGER_M,INTENT(IN)  :: KFLDN
INTEGER_M,INTENT(IN)  :: KFLDX
INTEGER_M,INTENT(IN)  :: KFLD
INTEGER_M,INTENT(IN)  :: KSEP
INTEGER_M,INTENT(IN)  :: KMAP(KPROMB,4,KFLEV)
REAL_B,INTENT(IN)     :: PSIGN(KPROMB,4,KFLEV)
LOGICAL,INTENT(IN)    :: LDVECADIN
REAL_B,INTENT(INOUT)  :: PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(INOUT)  :: PDLO(KPROMB,KFLEV,1:2)
REAL_B,INTENT(IN)     :: PDLAT5(KPROMB,KFLEV)
REAL_B,INTENT(IN)     :: PDLO5(KPROMB,KFLEV,1:2)
INTEGER_M,INTENT(IN)  :: KL0(KPROMB,KFLEV,1:2)
INTEGER_M,INTENT(OUT) :: KINC(KDIM*KFLEV+1,KPROMB)
REAL_B,INTENT(OUT)    :: PZINC(KDIM*KFLEV+1,KPROMB)
INTEGER_M,INTENT(IN)  :: KDIM
REAL_B,INTENT(INOUT)  :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL_B,INTENT(IN)     :: PXSL5(KPROMA*(KFLDX-KFLDN+1))
REAL_B,INTENT(IN)     :: PXF (KPROMB,KFLEV)
REAL_B,INTENT(OUT)    :: PXF5(KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IB, ILEV, JJLEV, JLEV, JROF, IBASE

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLAT5, ZDLO1, ZDLO15, ZDLO2, ZDLO25,&
          &ZVALLO1, ZVALLO15, ZVALLO2, ZVALLO25

! * LOCAL REAL ARRAYS:
REAL_B :: ZSUM(KPROMB,4,KFLEV)


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IBASE=(KFLD-1)*KPROMA

ILEV=1

IF( LSLADREP )THEN

  IF (.NOT.LDVECADIN) THEN

    DO JLEV=1,KFLEV

      DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)

!     Interpolation (TRAJECTORY).

        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)+1) + ZDLO15*&
         &( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)+1) + ZDLO25*&
         &( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO15 + ZDLAT5*(ZVALLO25-ZVALLO15)

!     Interpolation (adjoint).

        ZVALLO1=(_ONE_-ZDLAT5)*PXF(JROF,JLEV)
        ZVALLO2=ZDLAT5*PXF(JROF,JLEV)
        ZDLAT=(ZVALLO25-ZVALLO15)*PXF(JROF,JLEV)
        ZSUM(JROF,1,JLEV)= PSIGN(JROF,1,JLEV)*((_ONE_-ZDLO15)*ZVALLO1)
        ZSUM(JROF,2,JLEV)= PSIGN(JROF,2,JLEV)*(ZDLO15*ZVALLO1)
        ZDLO1=ZVALLO1*( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        ZSUM(JROF,3,JLEV)= PSIGN(JROF,3,JLEV)*((_ONE_-ZDLO25)*ZVALLO2)
        ZSUM(JROF,4,JLEV)= PSIGN(JROF,4,JLEV)*(ZDLO25*ZVALLO2)
        ZDLO2=ZVALLO2*( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
  
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2

      ENDDO
    ENDDO

    DO JROF=KSTART,KPROF
      DO JLEV=1,KFLEV
        PXSL(KMAP(JROF,1,JLEV))=PXSL(KMAP(JROF,1,JLEV))+ZSUM(JROF,1,JLEV)
        PXSL(KMAP(JROF,2,JLEV))=PXSL(KMAP(JROF,2,JLEV))+ZSUM(JROF,2,JLEV)
        PXSL(KMAP(JROF,3,JLEV))=PXSL(KMAP(JROF,3,JLEV))+ZSUM(JROF,3,JLEV)
        PXSL(KMAP(JROF,4,JLEV))=PXSL(KMAP(JROF,4,JLEV))+ZSUM(JROF,4,JLEV)
      ENDDO
    ENDDO

  ELSE

  DO JJLEV=1,KSEP
    DO JLEV=JJLEV,KFLEV,KSEP

      IB=(ILEV-1)*KDIM

!OCL NOVREC
      DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)

!     Interpolation (TRAJECTORY).

        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)+1) + ZDLO15*&
         &( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)+1) + ZDLO25*&
         &( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO15 + ZDLAT5*(ZVALLO25-ZVALLO15)

!     Interpolation (adjoint).

        KINC(IB+1,JROF)=IBASE+KMAP(JROF,1,JLEV)
        KINC(IB+2,JROF)=IBASE+KMAP(JROF,2,JLEV)
        KINC(IB+3,JROF)=IBASE+KMAP(JROF,3,JLEV)
        KINC(IB+4,JROF)=IBASE+KMAP(JROF,4,JLEV)

        ZVALLO1=(_ONE_-ZDLAT5)*PXF(JROF,JLEV)
        ZVALLO2=ZDLAT5*PXF(JROF,JLEV)
        ZDLAT=(ZVALLO25-ZVALLO15)*PXF(JROF,JLEV)
        PZINC(IB+1,JROF)=PSIGN(JROF,1,JLEV)*((_ONE_-ZDLO15)*ZVALLO1)
        PZINC(IB+2,JROF)=PSIGN(JROF,2,JLEV)*(ZDLO15*ZVALLO1)
        ZDLO1=ZVALLO1*( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        PZINC(IB+3,JROF)=PSIGN(JROF,3,JLEV)*((_ONE_-ZDLO25)*ZVALLO2)
        PZINC(IB+4,JROF)=PSIGN(JROF,4,JLEV)*(ZDLO25*ZVALLO2)
        ZDLO2=ZVALLO2*( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
  
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2

      ENDDO
      ILEV=ILEV+1
    ENDDO
  ENDDO

  ENDIF

ELSE         ! (non-reproducible)

  IF (.NOT.LDVECADIN) THEN

    DO JLEV=1,KFLEV
  
      DO JROF=KSTART,KPROF
  
!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)

!     Interpolation (TRAJECTORY).

        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)+1) + ZDLO15*&
         &( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)+1) + ZDLO25*&
         &( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO15 + ZDLAT5*(ZVALLO25-ZVALLO15)

!     Interpolation (adjoint).
  
        ZVALLO1=(_ONE_-ZDLAT5)*PXF(JROF,JLEV)
        ZVALLO2=ZDLAT5*PXF(JROF,JLEV)
        ZDLAT=(ZVALLO25-ZVALLO15)*PXF(JROF,JLEV)
        PXSL(KL0(JROF,JLEV,1)+1)=PXSL(KL0(JROF,JLEV,1)+1)&
         &+(_ONE_-ZDLO15)*ZVALLO1
        PXSL(KL0(JROF,JLEV,1)+2)=PXSL(KL0(JROF,JLEV,1)+2)&
         &+ZDLO15*ZVALLO1
        ZDLO1=ZVALLO1*( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        PXSL(KL0(JROF,JLEV,2)+1)=PXSL(KL0(JROF,JLEV,2)+1)&
         &+(_ONE_-ZDLO25)*ZVALLO2
        PXSL(KL0(JROF,JLEV,2)+2)=PXSL(KL0(JROF,JLEV,2)+2)&
         &+ZDLO25*ZVALLO2
        ZDLO2=ZVALLO2*( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
  
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
  
      ENDDO
    ENDDO

  ELSE

  DO JJLEV=1,KSEP
    DO JLEV=JJLEV,KFLEV,KSEP
  
      IB=(ILEV-1)*KDIM
    
!OCL NOVREC
      DO JROF=KSTART,KPROF
  
!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)

!     Interpolation (TRAJECTORY).

        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)+1) + ZDLO15*&
         &( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)+1) + ZDLO25*&
         &( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO15 + ZDLAT5*(ZVALLO25-ZVALLO15)

!     Interpolation (adjoint).

        KINC(IB+1,JROF)=IBASE+KL0(JROF,JLEV,1)+1
        KINC(IB+2,JROF)=IBASE+KL0(JROF,JLEV,1)+2
        KINC(IB+3,JROF)=IBASE+KL0(JROF,JLEV,2)+1
        KINC(IB+4,JROF)=IBASE+KL0(JROF,JLEV,2)+2
  
        ZVALLO1=(_ONE_-ZDLAT5)*PXF(JROF,JLEV)
        ZVALLO2=ZDLAT5*PXF(JROF,JLEV)
        ZDLAT=(ZVALLO25-ZVALLO15)*PXF(JROF,JLEV)
        PZINC(IB+1,JROF)=(_ONE_-ZDLO15)*ZVALLO1
        PZINC(IB+2,JROF)=ZDLO15*ZVALLO1
        ZDLO1=ZVALLO1*( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
        PZINC(IB+3,JROF)=(_ONE_-ZDLO25)*ZVALLO2
        PZINC(IB+4,JROF)=ZDLO25*ZVALLO2
        ZDLO2=ZVALLO2*( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
  
        PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
  
      ENDDO
      ILEV=ILEV+1
    ENDDO
  ENDDO

  ENDIF

ENDIF

RETURN
END SUBROUTINE LAIDLITLAD
