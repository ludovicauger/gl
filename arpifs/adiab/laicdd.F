      SUBROUTINE LAICDD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
     &                 ,KFLDN,KFLDX,KBUF
     &                 ,PDLAT,PDLO,PDX1,PDX2,PDX3,PDX4,PDY,KL0
     &                 ,LDTDLX,KDLX,PCUDWM
     &                 ,PXSL,PDUR,PXF)

#ifdef DOC

!**** *LAICDD  -  semi-LAgrangian scheme:
!                 BI-dimensional CUD-5 interpolations.

!      Purpose.
!      --------
!       Performs bi-dimensional CUD-5 interpolations.

!**   Interface.
!     ----------
!     *CALL*    *LAICDD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA        - horizontal dimension for grid-point quantities.
!          KPROMB        - horizontal dimension for interpolation point
!                          quantities.
!          KSTART        - first element of arrays where
!                          computations are performed.
!          KPROF         - depth of work.
!          KFLEV         - vertical dimension.
!          KFLDN         - number of the first field.
!          KFLDX         - number of the last field.
!          KBUF          - number of buffers.
!          PDLAT         - weight (distance) for horizontal linear
!                          interpolation on a same latitude.
!          PDLO          - weights (distances) for horizontal cubic
!                          interpolation on a same longitude.
!          PDX1 to PDX4  - weights for Hermite cubic interpolations
!                          on a same longitude.
!          PDY           - weights for Hermite cubic interpolations
!                          on a same latitude.
!          KL0           - index of the interpolation point.
!          LDTDLX        - .T.: test of useless interpolation is made.
!                          .F.: interpolation already made.
!          KDLX          - for the package of latitudes considered,
!                           and level JLEV:
!                           KDLX(JLEV)=0: all origin points O' verify
!                                         level(O')=JLEV.
!                           KDLX(JLEV)>0: level(O') may be different from JLEV.
!          PCUDWM        - weights for CUD-5 meridian derivatives.
!          PXSL          - semi-lagrangian variable to be interpolated.
!          PDUR          - longitudinal derivative of variable
!                          contained in PXSL.

!        OUTPUT:
!          PXF           - interpolated variable.

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Calls LACUDM.
!        Called by LARCIN.

!     Reference.
!     ----------


!     Author.
!     -------
!        M. TOLSTYKH and K. YESSAD

!     Modifications.
!     --------------
!        Original : JANUARY 1995. (merging of routines LAICDN and LAICDSW,
!                   harmonisation of code conventions and latitudes
!                   numbering with 12 points interpolation routine LAIDDI).
!        97-06-05   K. YESSAD: F90 rewriting, recover use of LACUDM instead
!                    of CRAY routine SGEMVX which is not available on VPP700.
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN)  :: KPROMA,KPROMB,KSTART,KPROF,KFLEV
      INTEGER,INTENT(IN)  :: KFLDN,KFLDX,KBUF
      REAL,INTENT(IN)     :: PDLAT(KPROMB,KFLEV)
      REAL,INTENT(IN)     :: PDLO(KPROMB,KFLEV,-3:6)
      REAL,INTENT(IN)     :: PDX1(KPROMB,KFLEV,-1:3)
      REAL,INTENT(IN)     :: PDX2(KPROMB,KFLEV,-1:3)
      REAL,INTENT(IN)     :: PDX3(KPROMB,KFLEV,-1:3)
      REAL,INTENT(IN)     :: PDX4(KPROMB,KFLEV,-1:3)
      REAL,INTENT(IN)     :: PDY(KPROMB,KFLEV,4)
      INTEGER,INTENT(IN)  :: KL0(KPROMB,KFLEV,-3:6)
      LOGICAL,INTENT(IN)  :: LDTDLX
      INTEGER,INTENT(IN)  :: KDLX(KFLEV)
      REAL,INTENT(IN)     :: PCUDWM(-3:6,2)
      REAL,INTENT(IN)     :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
      REAL,INTENT(IN)     :: PDUR(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
      REAL,INTENT(OUT)    :: PXF(KPROMB,KFLEV)
!     LOCAL:
      REAL ZUHX(KSTART:KPROF,-3:6)
      REAL ZDV1(KSTART:KPROF)
      REAL ZDV2(KSTART:KPROF)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

      DO JLEV=1,KFLEV

        IF (LDTDLX.AND.KDLX(JLEV).EQ.0) THEN

!         Useless interpolation (quantity later multiplied by 0).
          DO JROF=KSTART,KPROF
            PXF(JROF,JLEV)=0.
          ENDDO

        ELSE

!         Hermite cubic interpolation for latitudes -1 to 3.
          DO JN = -1 , 3
!DIR$ IVDEP
!OCL NOVREC
            DO JROF=KSTART,KPROF
              IXP=KL0(JROF,JLEV,JN)+1
              ZUHX(JROF,JN)=PDX2(JROF,JLEV,JN)*PXSL(IXP+1)
     &                     +PDX4(JROF,JLEV,JN)*PDUR(IXP+1)
     &                     +PDX3(JROF,JLEV,JN)*PDUR(IXP)
     &                     +PDX1(JROF,JLEV,JN)*PXSL(IXP)
            ENDDO
          ENDDO
!         Linear interpolation for latitudes -3,-2,4,5,6.
!DIR$ IVDEP
!OCL NOVREC
          DO JROF=KSTART,KPROF
            IXP=KL0(JROF,JLEV,-3)+1
            ZUHX(JROF,-3)=PXSL(IXP)
     &                   +PDLO(JROF,JLEV,-3)*(PXSL(IXP+1)-PXSL(IXP))
            IXP=KL0(JROF,JLEV,-2)+1
            ZUHX(JROF,-2)=PXSL(IXP)
     &                   +PDLO(JROF,JLEV,-2)*(PXSL(IXP+1)-PXSL(IXP))
            IXP=KL0(JROF,JLEV,4)+1
            ZUHX(JROF,4)=PXSL(IXP)
     &                  +PDLO(JROF,JLEV,4)*(PXSL(IXP+1)-PXSL(IXP))
            IXP=KL0(JROF,JLEV,5)+1
            ZUHX(JROF,5)=PXSL(IXP)
     &                  +PDLO(JROF,JLEV,5)*(PXSL(IXP+1)-PXSL(IXP))
            IXP=KL0(JROF,JLEV,6)+1
            ZUHX(JROF,6)=PXSL(IXP)
     &                  +PDLO(JROF,JLEV,6)*(PXSL(IXP+1)-PXSL(IXP))
          ENDDO

!         Computation of meridian derivatives for levels 1 and 2.

          CALL LACUDM((KPROF-KSTART+1),PCUDWM,ZUHX,ZDV1,ZDV2)

!         Hermite meridian interpolations.
!DIR$ IVDEP
!OCL NOVREC
          DO JROF=KSTART,KPROF
            PXF(JROF,JLEV)=PDY(JROF,JLEV,2)*ZUHX(JROF,2)
     &                    +PDY(JROF,JLEV,4)*ZDV2(JROF)
     &                    +PDY(JROF,JLEV,3)*ZDV1(JROF)
     &                    +PDY(JROF,JLEV,1)*ZUHX(JROF,1)
          ENDDO

        ENDIF

      ENDDO

! ---------------------------------------------------------------

      RETURN
      END SUBROUTINE LAICDD


