      SUBROUTINE LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
     &                 ,KFLDN,KFLDX,KBUF
     &                 ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0
     &                 ,PXSL,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAIDDITLAD - semi-LAgrangian scheme:    (adjoint version)
!                 BI-dimensional 12 points interpolations.
!     N.B.: Not to be confused with LAIDDIAD, which is used when the
!     interpolation point is NOT a function of the control variable!

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0
!                      ,PXSL,PXSL5,PXF,PXF5)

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
! ----------------------- trajectory variables ----------------------------
!          PDLAT5  - latitudinal distance
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
! -------------------------------------------------------------------------
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXF     - interpolated variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          PXF5    - interpolated variable.    (trajectory)

!        INPUT/OUTPUT:
!          PDLAT   - latitudinal distance [not used, not changed]
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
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
!        Original : 98/10/16.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PDLAT5 (KPROMB,KFLEV)
      REAL PCLA5 (KPROMB,KFLEV,2:4)
      REAL PDLO5 (KPROMB,KFLEV,0:3)
      INTEGER KL0(KPROMB,KFLEV,0:3)
      REAL PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
      REAL PXF (KPROMB,KFLEV)
!     OUTPUT:
      REAL PXF5 (KPROMB,KFLEV)
!     INPUT/OUTPUT:
      REAL PDLAT (KPROMB,KFLEV)
      REAL PCLA (KPROMB,KFLEV,2:4)
      REAL PDLO (KPROMB,KFLEV,0:3)
      REAL PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     FUNCTIONS:
      FCLO1(PD)=-PD*(PD-1.)*(PD-2.)/6.
      FCLO2(PD)= 0.5*(PD+1.)*(PD-2.)*(PD-1.)
      FCLO3(PD)=-0.5*(PD+1.)*(PD-2.)* PD
      FCLO4(PD)=PD*(PD-1.)*(PD+1.)/6.
      FDCLO1(PD)=-(3.*PD*(PD-2.)+2.)/6.
      FDCLO2(PD)= 0.5*(3.*PD*PD-4.*PD-1.)
      FDCLO3(PD)=-0.5*(3.*PD*PD-2.*PD-2.)
      FDCLO4(PD)=(3.*PD*PD-1.)/6.

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


      DO JLEV=1,KFLEV

!OCL NOVREC
        DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

          ZDLAT5 =PDLAT5(JROF,JLEV)
          ZCLA25 =PCLA5(JROF,JLEV,2)
          ZCLA35 =PCLA5(JROF,JLEV,3)
          ZCLA45 =PCLA5(JROF,JLEV,4)

          ZDLO5  =PDLO5(JROF,JLEV,0)
          ZDLO15 =PDLO5(JROF,JLEV,1)
          ZDLO25 =PDLO5(JROF,JLEV,2)
          ZDLO35 =PDLO5(JROF,JLEV,3)

          Z115=PXSL5(KL0(JROF,JLEV,1)+1) 
          Z215=PXSL5(KL0(JROF,JLEV,1)+2)
          Z125=PXSL5(KL0(JROF,JLEV,2)+1)
          Z225=PXSL5(KL0(JROF,JLEV,2)+2)        

!        interpolation (TRAJECTORY).

          ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *
     &       ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
          ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )
     &       +FCLO2(ZDLO15)*
     &       ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )
     &       +FCLO3(ZDLO15)*
     &       ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )
     &       +FCLO4(ZDLO15)*
     &       ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )
          ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )
     &       +FCLO2(ZDLO25)*
     &       ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )
     &       +FCLO3(ZDLO25)*
     &       ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )
     &       +FCLO4(ZDLO25)*
     &       ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )
          ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*
     &       ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )

!         May not need this, but keep it for now:
          PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )
     &       + ZCLA35 * (ZVALLO25-ZVALLO5 )
     &       + ZCLA45 * (ZVALLO35-ZVALLO5 )

!        interpolation (adjoint).

          ZVALLO=(1.0-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
          ZVALLO1=ZCLA25*PXF(JROF,JLEV)
          ZVALLO2=ZCLA35*PXF(JROF,JLEV)
          ZVALLO3=ZCLA45*PXF(JROF,JLEV)

          ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)

          PXSL(KL0(JROF,JLEV,0)+1)=PXSL(KL0(JROF,JLEV,0)+1)
     &        +(1.0-ZDLO5)*ZVALLO
          PXSL(KL0(JROF,JLEV,0)+2)=PXSL(KL0(JROF,JLEV,0)+2)
     &        +ZDLO5*ZVALLO
          ZDLO=ZVALLO*
     &       ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )

          PXSL(KL0(JROF,JLEV,1))=PXSL(KL0(JROF,JLEV,1)) + 
     &       (1.0-FCLO2(ZDLO15)-FCLO3(ZDLO15)-FCLO4(ZDLO15))*ZVALLO1
          PXSL(KL0(JROF,JLEV,1)+1)=PXSL(KL0(JROF,JLEV,1)+1) + 
     &       FCLO2(ZDLO15)*ZVALLO1
          PXSL(KL0(JROF,JLEV,1)+2)=PXSL(KL0(JROF,JLEV,1)+2) + 
     &       FCLO3(ZDLO15)*ZVALLO1
          PXSL(KL0(JROF,JLEV,1)+3)=PXSL(KL0(JROF,JLEV,1)+3) + 
     &       FCLO4(ZDLO15)*ZVALLO1
          ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*FDCLO2(ZDLO15)
     &         +(Z215-PXSL5(KL0(JROF,JLEV,1)))*FDCLO3(ZDLO15)
     &         +(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))
     &         *FDCLO4(ZDLO15)) * ZVALLO1

          PXSL(KL0(JROF,JLEV,2))=PXSL(KL0(JROF,JLEV,2)) + 
     &       (1.0-FCLO2(ZDLO25)-FCLO3(ZDLO25)-FCLO4(ZDLO25))*ZVALLO2
          PXSL(KL0(JROF,JLEV,2)+1)=PXSL(KL0(JROF,JLEV,2)+1) + 
     &       FCLO2(ZDLO25)*ZVALLO2
          PXSL(KL0(JROF,JLEV,2)+2)=PXSL(KL0(JROF,JLEV,2)+2) + 
     &       FCLO3(ZDLO25)*ZVALLO2
          PXSL(KL0(JROF,JLEV,2)+3)=PXSL(KL0(JROF,JLEV,2)+3) + 
     &       FCLO4(ZDLO25)*ZVALLO2
          ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*FDCLO2(ZDLO25)
     &         +(Z225-PXSL5(KL0(JROF,JLEV,2)))*FDCLO3(ZDLO25)
     &         +(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))
     &         *FDCLO4(ZDLO25)) * ZVALLO2

          PXSL(KL0(JROF,JLEV,3)+1)=PXSL(KL0(JROF,JLEV,3)+1)
     &        +(1.0-ZDLO35)*ZVALLO3
          PXSL(KL0(JROF,JLEV,3)+2)=PXSL(KL0(JROF,JLEV,3)+2)
     &        +ZDLO35*ZVALLO3
          ZDLO3=ZVALLO3*
     &       ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )

          PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
          PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
          PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4

          PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
          PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
          PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3

        ENDDO

      ENDDO

      RETURN
      END SUBROUTINE LAIDDITLAD


