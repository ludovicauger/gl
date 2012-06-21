      SUBROUTINE ESPLIN(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUX,KSTART,
     &  KDLSM,KDGSA,KDGEN,KNUBI,PWORK,PALFA,LDBIX,LDBIY)


!   purpose  :
!   --------
!     Make spline extension.

!    *CALL* *ESPLIN(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUX,KSTART,KDLSM,
!    S  KDGSA,KDGEN,KNUBI,PWORK,PALFA,LDBIX,LDBIY)

!      externals :
!      ----------
!             None

!      explicit arguments :
!      ------------------
!     KDLUN : lower bound for the x (or longitude) dimension
!             of the gridpoint array
!     KDLON : upper bound for the x (or longitude) dimension
!             of the gridpoint array on C U I U E
!     KDGUN : lower bound for the y (or latitude) dimension
!             of the gridpoint array
!     KDGL : upper bound for the y (or latitude) dimension
!             of the gridpoint array on C U I U E
!     KDLUX : upper bound for the x (or longitude) dimension
!             of  C U I.
!     KDGUX : upper bound for the y (or latitude) dimension
!             of  C U I.
!     KSTART : first dimension in x direction of g-p array
!     KDLSM  : last dimension in x direction of g-p array
!     KDGSA  : first dimension in y of g-p array
!     KDGEN  :  last dimension in y of g-p array
!     KNUBI  : number of levels to biperiodicise
!     PWORK : gridpoint array on C U I U E.
!     PALFA : boundary condition of a spline:
!             = 0. ... natural spline
!             = 1. ... boundary condition computed differentially
!                      (additional option)
!     LDBIX : .TRUE. biperiodicisation in x  ( and vice versa )
!     LDBIY : .TRUE. biperiodicisation in y  ( and vice versa )

!      references :
!      ----------

!      author :
!      ------
!          Michal Batka and Radmila Bubnova ( B & B )
!      modification :
!      Checked 95-06-04 :  F90-LD
!      -----------------------------------------------

      IMPLICIT LOGICAL (L)

!      arrays :
!     --------
      REAL PWORK(KSTART:KDLSM,KNUBI,KDGSA:KDGEN)


!     local arrays :
!     ------------

!*         1. Spline   Extension.
!             -------------------


      IENDX = KDGUX
      IENDY = KDLON
      IF(LDBIX.AND.(.NOT.LDBIY)) THEN
        IENDY = KDLUN - 1
      ELSEIF((.NOT.LDBIX).AND.LDBIY) THEN
        IENDX = KDGUN - 1
        IENDY = KDLUX
      ELSEIF((.NOT.LDBIX).AND.(.NOT.LDBIY)) THEN
        RETURN
      ENDIF

      DO JFL = 1, KNUBI

        ZK    = REAL(KDLON-KDLUX+1)
        ZKP1  = ZK + 1.
        ZLAMB = ZK/ZKP1
        ZNY   = PALFA/ZKP1

        DO JLAT=KDGUN,IENDX

          ZEPSA = ((PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK -
     &     PWORK(KDLUX,JFL,JLAT)+PWORK(KDLUX-1,JFL,JLAT))*6./ZKP1 -
     &     ZNY*(PWORK(KDLUX,JFL,JLAT)-2.* PWORK(KDLUX-1,JFL,JLAT)+
     &     PWORK(KDLUX-2,JFL,JLAT))

          ZEPSB = (PWORK(KDLUN+1,JFL,JLAT)-PWORK(KDLUN,JFL,JLAT) -
     &     (PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK)*6./ZKP1-
     &     ZNY*(PWORK(KDLUN+2,JFL,JLAT)-2.* PWORK(KDLUN+1,JFL,JLAT)+
     &     PWORK(KDLUN,JFL,JLAT))

          ZMM = 4. - ZLAMB*ZLAMB
          ZM1 = (2.*ZEPSA - ZLAMB*ZEPSB)/ZMM
          ZM2 = (2.*ZEPSB - ZLAMB*ZEPSA)/ZMM
          ZA  = PWORK(KDLUX,JFL,JLAT)
          ZB  = (PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK-
     &     (2.*ZM1 + ZM2) * ZK/6.
          ZC  = 0.5 * ZM1
          ZD  = (ZM2 - ZM1)/(6.*ZK)

          DO JLON=KDLUX+1,KDLON

            ZJ  = REAL(JLON - KDLUX)
            PWORK(JLON,JFL,JLAT) = ZA + ZJ * (ZB + ZJ * (ZC + ZD * ZJ))
          ENDDO
        ENDDO

        ZK   = REAL(KDGL - KDGUX + 1)
        ZKP1 = ZK + 1
        ZLAM = ZK/ZKP1
        ZNY  = PALFA/ZKP1

        DO JLON=KDLUN,IENDY

          ZEPSA = ((PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK -
     &     PWORK(JLON,JFL,KDGUX)+PWORK(JLON,JFL,KDGUX-1))*6./ZKP1-
     &     ZNY*(PWORK(JLON,JFL,KDGUX)-2.*PWORK(JLON,JFL,KDGUX-1)+
     &     PWORK(JLON,JFL,KDGUX-2))

          ZEPSB = (PWORK(JLON,JFL,KDGUN+1)-PWORK(JLON,JFL,KDGUN) -
     &     (PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK)*6./ZKP1-
     &     ZNY*(PWORK(JLON,JFL,KDGUN+2)-2.*PWORK(JLON,JFL,KDGUN+1) +
     &     PWORK(JLON,JFL,KDGUN))

          ZMM = 4. - ZLAMB*ZLAMB
          ZM1 = (2.*ZEPSA - ZLAMB*ZEPSB)/ ZMM
          ZM2 = (2.*ZEPSB - ZLAMB*ZEPSA)/ ZMM
          ZA  = PWORK(JLON,JFL,KDGUX)
          ZB  = (PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK - (2.*
     &     ZM1
     &     + ZM2) * ZK/6.
          ZC  = 0.5 * ZM1
          ZD  = (ZM2 - ZM1)/(6.*ZK)

          DO JLAT=KDGUX+1,KDGL

            ZJ = REAL(JLAT - KDGUX)

            PWORK(JLON,JFL,JLAT) = ZA +ZJ*(ZB +ZJ*(ZC + ZJ * ZD))
          ENDDO
        ENDDO

      ENDDO

      RETURN
      END SUBROUTINE ESPLIN


