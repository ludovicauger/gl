      SUBROUTINE LAICDT(KPROMA,KPROMB,KSTART,KPROF,KFLEV
     &          ,KFLDN,KFLDX,KBUF
     &          ,PDLAT,PDLO,PDX1,PDX2,PDX3,PDX4,PDY,KL0,PVINTW,PCUDWM
     &          ,PXSL,PDUR,PXF)

#ifdef DOC

!**** *LAICDT  -  semi-LAgrangian scheme:
!                 TRI-dimensional CUD-5 interpolations.

!      Purpose.
!      --------
!       Performs tri-dimensional CUD-5 interpolations.
!       Horizontal interpolations performed are:
!        - bilinear interpolations on levels 0 and 3.
!        - CUD-5 interpolations on levels 1 and 2.
!       Vertical interpolations performed are cubic interpolations.

!**   Interface.
!     ----------
!     *CALL*    *LAICDT(...)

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
!          PVINTW        - weights for cubic vertical interpolation.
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
!        M. TOLSTYKH

!     Modifications.
!     --------------
!        Original : DECEMBER 1994.
!        Modified by K. YESSAD: harmonisation of code conventions with
!             32 points interpolation routine LAITRI.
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
      REAL,INTENT(IN)     :: PVINTW(KPROMB,KFLEV,2:4)
      REAL,INTENT(IN)     :: PCUDWM(-3:6,2)
      REAL,INTENT(IN)     :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
      REAL,INTENT(IN)     :: PDUR(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
      REAL,INTENT(OUT)    :: PXF(KPROMB,KFLEV)
!     LOCAL:
      REAL ZUHX(KSTART:KPROF,KFLEV,2,-3:6)
      REAL ZDV1(KSTART:KPROF,KFLEV,2)
      REAL ZDV2(KSTART:KPROF,KFLEV,2)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

      IV0L1=1
      IV0L2=2
      IV1L1=1+KPROMA
      IV1L2=2+KPROMA
      IV2L1=IV1L1+KPROMA
      IV2L2=IV1L2+KPROMA
      IV3L1=IV2L1+KPROMA
      IV3L2=IV2L2+KPROMA

      DO JLEV=1,KFLEV

!       Hermite cubic interpolation for levels 1 and 2, latitudes -1 to 3.
        DO JN = -1 , 3
!DIR$ IVDEP
!OCL NOVREC
          DO JROF=KSTART,KPROF
            IXP=KL0(JROF,JLEV,JN)+IV1L1
            ZUHX(JROF,JLEV,1,JN)=PDX2(JROF,JLEV,JN)*PXSL(IXP+1)
     &                          +PDX4(JROF,JLEV,JN)*PDUR(IXP+1)
     &                          +PDX3(JROF,JLEV,JN)*PDUR(IXP)
     &                          +PDX1(JROF,JLEV,JN)*PXSL(IXP)
            IXPP=KL0(JROF,JLEV,JN)+IV2L1
            ZUHX(JROF,JLEV,2,JN)=PDX2(JROF,JLEV,JN)*PXSL(IXPP+1)
     &                          +PDX4(JROF,JLEV,JN)*PDUR(IXPP+1)
     &                          +PDX3(JROF,JLEV,JN)*PDUR(IXPP)
     &                          +PDX1(JROF,JLEV,JN)*PXSL(IXPP)
          ENDDO
        ENDDO
!       Linear interpolation for levels 1 and 2, latitudes -3,-2,4,5,6.
!DIR$ IVDEP
!OCL NOVREC
        DO JROF=KSTART,KPROF
          IXP=KL0(JROF,JLEV,-3)+IV1L1
          ZUHX(JROF,JLEV,1,-3)=PXSL(IXP)
     &              +PDLO(JROF,JLEV,-3)*(PXSL(IXP+1)-PXSL(IXP))
          IXPP=KL0(JROF,JLEV,-3)+IV2L1
          ZUHX(JROF,JLEV,2,-3)=PXSL(IXPP)
     &              +PDLO(JROF,JLEV,-3)*(PXSL(IXPP+1)-PXSL(IXPP))
          IXP=KL0(JROF,JLEV,-2)+IV1L1
          ZUHX(JROF,JLEV,1,-2)=PXSL(IXP)
     &              +PDLO(JROF,JLEV,-2)*(PXSL(IXP+1)-PXSL(IXP))
          IXPP=KL0(JROF,JLEV,-2)+IV2L1
          ZUHX(JROF,JLEV,2,-2)=PXSL(IXPP)
     &              +PDLO(JROF,JLEV,-2)*(PXSL(IXPP+1)-PXSL(IXPP))
          IXP=KL0(JROF,JLEV,4)+IV1L1
          ZUHX(JROF,JLEV,1,4)=PXSL(IXP)
     &              +PDLO(JROF,JLEV,4)*(PXSL(IXP+1)-PXSL(IXP))
          IXPP=KL0(JROF,JLEV,4)+IV2L1
          ZUHX(JROF,JLEV,2,4)=PXSL(IXPP)
     &              +PDLO(JROF,JLEV,4)*(PXSL(IXPP+1)-PXSL(IXPP))
          IXP=KL0(JROF,JLEV,5)+IV1L1
          ZUHX(JROF,JLEV,1,5)=PXSL(IXP)
     &              +PDLO(JROF,JLEV,5)*(PXSL(IXP+1)-PXSL(IXP))
          IXPP=KL0(JROF,JLEV,5)+IV2L1
          ZUHX(JROF,JLEV,2,5)=PXSL(IXPP)
     &              +PDLO(JROF,JLEV,5)*(PXSL(IXPP+1)-PXSL(IXPP))
          IXP=KL0(JROF,JLEV,6)+IV1L1
          ZUHX(JROF,JLEV,1,6)=PXSL(IXP)
     &              +PDLO(JROF,JLEV,6)*(PXSL(IXP+1)-PXSL(IXP))
          IXPP=KL0(JROF,JLEV,6)+IV2L1
          ZUHX(JROF,JLEV,2,6)=PXSL(IXPP)
     &              +PDLO(JROF,JLEV,6)*(PXSL(IXPP+1)-PXSL(IXPP))
        ENDDO

      ENDDO

!     Computation of meridian derivatives for levels 1 and 2.

      CALL LACUDM((KPROF-KSTART+1)*KFLEV*2,PCUDWM,ZUHX,ZDV1,ZDV2)

      DO JLEV=1,KFLEV
!       Bilinear interpolations for levels 0 and 3.
!       Hermite meridian interpolations for levels 1 and 2.
!       Then vertical cubic interpolation.
!DIR$ IVDEP
!OCL NOVREC
        DO JROF=KSTART,KPROF
          ZDLO1 =PDLO(JROF,JLEV,1)
          ZDLO2 =PDLO(JROF,JLEV,2)
          ZSSLO1=PXSL(KL0(JROF,JLEV,1)+IV0L1) + ZDLO1*
     &     ( PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1) )
          ZSSLO2=PXSL(KL0(JROF,JLEV,2)+IV0L1) + ZDLO2*
     &     ( PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1) )
          ZIILO1=PXSL(KL0(JROF,JLEV,1)+IV3L1) + ZDLO1*
     &     ( PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1) )
          ZIILO2=PXSL(KL0(JROF,JLEV,2)+IV3L1) + ZDLO2*
     &     ( PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1) )
          ZSS=ZSSLO1+PDLAT(JROF,JLEV)*(ZSSLO2-ZSSLO1)
          ZII=ZIILO1+PDLAT(JROF,JLEV)*(ZIILO2-ZIILO1)
          ZSI=PDY(JROF,JLEV,2)*ZUHX(JROF,JLEV,1,2)
     &       +PDY(JROF,JLEV,4)*ZDV2(JROF,JLEV,1)
     &       +PDY(JROF,JLEV,3)*ZDV1(JROF,JLEV,1)
     &       +PDY(JROF,JLEV,1)*ZUHX(JROF,JLEV,1,1)
          ZIS=PDY(JROF,JLEV,2)*ZUHX(JROF,JLEV,2,2)
     &       +PDY(JROF,JLEV,4)*ZDV2(JROF,JLEV,2)
     &       +PDY(JROF,JLEV,3)*ZDV1(JROF,JLEV,2)
     &       +PDY(JROF,JLEV,1)*ZUHX(JROF,JLEV,2,1)
          PXF(JROF,JLEV)=ZSS
     &       +(ZSI-ZSS)*PVINTW(JROF,JLEV,2)
     &       +(ZIS-ZSS)*PVINTW(JROF,JLEV,3)
     &       +(ZII-ZSS)*PVINTW(JROF,JLEV,4)
        ENDDO
      ENDDO

! ---------------------------------------------------------------

      RETURN
      END SUBROUTINE LAICDT


