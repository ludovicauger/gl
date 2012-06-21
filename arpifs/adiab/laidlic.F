      SUBROUTINE LAIDLIC(KPROMA,KPROMB,KSTART,KPROF,KFLEV
     &                  ,KFLDN,KFLDX,KBUF
     &                  ,PDLAT,PDLO,KL0
     &                  ,PXSL,PXF)

#ifdef DOC
!**** *LAIDLIC  -  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLIC(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                       ,KFLDN,KFLDX,KBUF
!                       ,PDLAT,PDLO,KL0
!                       ,PXSL,PXF)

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
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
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
!        Called by LARCIN.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutines LAGINL3
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        Drasco Vasiljevic, Ad Stoffelen  ECMWF    16/08/93   :
!                            -   After LAIDLI, but closest point
!     E.Andersson 96-07-08 : Fujitsu vectorisation
!     ------------------------------------------------------------------
#endif
!     INPUT:
      REAL PDLAT(KPROMB,KFLEV)
      REAL PDLO (KPROMB,KFLEV,1:2)
      INTEGER KL0(KPROMB,KFLEV,1:2)
      REAL PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
      REAL PXF (KPROMB,KFLEV)
!     LOCAL ARRAYS:
      REAL ZW   (KPROMB,2,2)
      REAL ZWMAX(KPROMB)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

!        1.1   Computation of coordinates and distances.

      ILEV=1
      DO JROF=KSTART,KPROF
        ZDLAT =PDLAT(JROF,ILEV)

        ZDLO1 =PDLO(JROF,ILEV,1)
        ZDLO2 =PDLO(JROF,ILEV,2)

        ZW(JROF,1,1) = (1.-ZDLO1)*(1.-ZDLAT)
        ZW(JROF,1,2) =     ZDLO1 *(1.-ZDLAT)
        ZW(JROF,2,1) = (1.-ZDLO2)*    ZDLAT
        ZW(JROF,2,2) =     ZDLO2 *    ZDLAT
        ZWMAX(JROF) = MAX(ZW(JROF,1,1),ZW(JROF,1,2)
     &                   ,ZW(JROF,2,1),ZW(JROF,2,2))
      ENDDO

!        1.2   Pick nearest point

      DO JROF=KSTART,KPROF
        IF(ZWMAX(JROF).EQ.ZW(JROF,1,1) )THEN
          IPNT1 = 1
          IPNT2 = 1
        ELSEIF(ZWMAX(JROF).EQ.ZW(JROF,1,2) )THEN
          IPNT1 = 1
          IPNT2 = 2
        ELSEIF(ZWMAX(JROF).EQ.ZW(JROF,2,1) )THEN
          IPNT1 = 2
          IPNT2 = 1
        ELSEIF(ZWMAX(JROF).EQ.ZW(JROF,2,2) )THEN
          IPNT1 = 2
          IPNT2 = 2
        ENDIF
        DO JLEV=1,KFLEV
          PXF(JROF,JLEV) = PXSL(KL0(JROF,JLEV,IPNT1)+IPNT2)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE LAIDLIC


