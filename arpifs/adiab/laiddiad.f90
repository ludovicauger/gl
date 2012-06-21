      SUBROUTINE LAIDDIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
     &                   ,KFLDN,KFLDX,KBUF
     &                   ,PCLA,PDLO,KL0,LDTDLX,KDLX
     &                   ,PXSL,PXF)

#ifdef DOC
!**** *LAIDDIAD-  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations (adjoint)

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                        ,KFLDN,KFLDX,KBUF
!                        ,PCLA,PDLO,KL0
!                        ,PXSL,PXF)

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
!          KBUF    - number of buffers.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          LDTDLX  - .T.: test of useless interpolation is made.
!                    .F.: interpolation already made.
!          KDLX    - highest value of ABS( layer of the origin point O'
!                     - layer of the final point F ).
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          PXF     - interpolated variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by SLINTAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        D. Vasiljevic

!     Modifications.
!     --------------
!        Original : 20/05/92
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!     INPUT:
      REAL PCLA (KPROMB,KFLEV,2:4)
      REAL PDLO (KPROMB,KFLEV,0:3)
      INTEGER KL0(KPROMB,KFLEV,0:3)
      REAL PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
      REAL PXF (KPROMB,KFLEV)
!     FUNCTIONS:
      FCLO1(PD)=-PD*(PD-1.)*(PD-2.)/6.
      FCLO2(PD)= 0.5*(PD+1.)*(PD-2.)*(PD-1.)
      FCLO3(PD)=-0.5*(PD+1.)*(PD-2.)* PD
      FCLO4(PD)=PD*(PD-1.)*(PD+1.)/6.

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


      DO JROF=KSTART,KPROF
!DIR$ IVDEP
!OCL NOVREC
        DO JLEV=1,KFLEV

          ZCLA2 =PCLA(JROF,JLEV,2)
          ZCLA3 =PCLA(JROF,JLEV,3)
          ZCLA4 =PCLA(JROF,JLEV,4)

          ZDLO  =PDLO(JROF,JLEV,0)
          ZDLO1 =PDLO(JROF,JLEV,1)
          ZDLO2 =PDLO(JROF,JLEV,2)
          ZDLO3 =PDLO(JROF,JLEV,3)

!     interpolation.

          ZVALLO  = PXF(JROF,JLEV)*(1-ZCLA2-ZCLA3-ZCLA4)
          ZVALLO1 = PXF(JROF,JLEV)*ZCLA2
          ZVALLO2 = PXF(JROF,JLEV)*ZCLA3
          ZVALLO3 = PXF(JROF,JLEV)*ZCLA4

          PXSL(KL0(JROF,JLEV,3)+1) = PXSL(KL0(JROF,JLEV,3)+1) +
     &     ZVALLO3*(1-ZDLO3)
          PXSL(KL0(JROF,JLEV,3)+2) = PXSL(KL0(JROF,JLEV,3)+2) +
     &     ZVALLO3*ZDLO3

          PXSL(KL0(JROF,JLEV,2)  ) = PXSL(KL0(JROF,JLEV,2)  ) +
     &     ZVALLO2*(1-FCLO2(ZDLO2)
     &     -FCLO3(ZDLO2)
     &     -FCLO4(ZDLO2))
          PXSL(KL0(JROF,JLEV,2)+1) = PXSL(KL0(JROF,JLEV,2)+1) +
     &     ZVALLO2*FCLO2(ZDLO2)
          PXSL(KL0(JROF,JLEV,2)+2) = PXSL(KL0(JROF,JLEV,2)+2) +
     &     ZVALLO2*FCLO3(ZDLO2)
          PXSL(KL0(JROF,JLEV,2)+3) = PXSL(KL0(JROF,JLEV,2)+3) +
     &     ZVALLO2*FCLO4(ZDLO2)

          PXSL(KL0(JROF,JLEV,1)  ) = PXSL(KL0(JROF,JLEV,1)  ) +
     &     ZVALLO1*(1-FCLO2(ZDLO1)
     &     -FCLO3(ZDLO1)
     &     -FCLO4(ZDLO1))
          PXSL(KL0(JROF,JLEV,1)+1) = PXSL(KL0(JROF,JLEV,1)+1) +
     &     ZVALLO1*FCLO2(ZDLO1)
          PXSL(KL0(JROF,JLEV,1)+2) = PXSL(KL0(JROF,JLEV,1)+2) +
     &     ZVALLO1*FCLO3(ZDLO1)
          PXSL(KL0(JROF,JLEV,1)+3) = PXSL(KL0(JROF,JLEV,1)+3) +
     &     ZVALLO1*FCLO4(ZDLO1)

          PXSL(KL0(JROF,JLEV,0)+1) = PXSL(KL0(JROF,JLEV,0)+1) +
     &     ZVALLO*(1-ZDLO)
          PXSL(KL0(JROF,JLEV,0)+2) = PXSL(KL0(JROF,JLEV,0)+2) +
     &     ZVALLO*ZDLO

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE LAIDDIAD



