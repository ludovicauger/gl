      SUBROUTINE LARCHE(KPROMA,KSTART,KPROF,KFLEV
     &                 ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &                 ,PLOCEN,PMUCEN,PCOLON,PSILON
     &                 ,PGEMU,PGSQM2,PGECLO,PGESLO
     &                 ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &                 ,KROT,PLON,PLAT,PO,PQ)

#ifdef DOC
!**** *LARCHE  -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin
!                 point).

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!**   Interface.
!     ----------
!        *CALL* *LARCHE(KPROMA,KSTART,KPROF,KFLEV
!                      ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
!                      ,PLOCEN,PMUCEN,PCOLON,PSILON
!                      ,PGEMU,PGSQM2,PGECLO,PGESLO
!                      ,PCOSCO,PSINCO,PSINLA,PCOPHI
!                      ,KROT,PLON,PLAT,PO,PQ)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
!                    pole.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT:
!          PLON    - longitude of the interpolation point in the
!                    work sphere.
!          PLAT    - latitude of the interpolation point in the
!                    work sphere.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.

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
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!     ------------------------------------------------------------------
#endif
!     INPUT:
      REAL PCOLON(KPROMA)
      REAL PSILON(KPROMA)
      REAL PGEMU (KPROMA)
      REAL PGSQM2(KPROMA)
      REAL PGECLO(KPROMA)
      REAL PGESLO(KPROMA)
      REAL PCOSCO(KPROMA,KFLEV)
      REAL PSINCO(KPROMA,KFLEV)
      REAL PSINLA(KPROMA,KFLEV)
      REAL PCOPHI(KPROMA,KFLEV)
!     OUTPUT:
      REAL PLON(KPROMA,KFLEV)
      REAL PLAT(KPROMA,KFLEV)
      REAL PO  (KPROMA,KFLEV)
      REAL PQ  (KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------


      ZEPS=1.E-14

      IF(KSTTYP.EQ.1) THEN

!        POLE STRETCHING, NO POLE TILTING.

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            ZCOSLR=SQRT(PCOSCO(JROF,JLEV)*PCOSCO(JROF,JLEV)
     &       +PSINCO(JROF,JLEV)*PSINCO(JROF,JLEV))
            ZCOSLR=MAX(ZEPS,ZCOSLR)
            ZFACT = PDSTRET/(PC2P1-PC2M1*PSINLA(JROF,JLEV))
            ZCOSCO= PCOSCO(JROF,JLEV)*ZFACT
            ZSINCO= PSINCO(JROF,JLEV)*ZFACT
            ZCOSLA= ZCOSLR*ZFACT
            ZSINLA= (PC2P1*PSINLA(JROF,JLEV)-PC2M1)
     &       /(PC2P1-PC2M1*PSINLA(JROF,JLEV))
            ZXX   = PCOLON(JROF)*ZCOSCO-PSILON(JROF)*ZSINCO
            ZYY   = PSILON(JROF)*ZCOSCO+PCOLON(JROF)*ZSINCO
            ZMU   = MAX(-1.,MIN(1.,ZSINLA))
            ZZW   = MAX(-1.,MIN(1.,ZXX/ZCOSLA))

            PLAT(JROF,JLEV)=ASIN(ZMU)
            PLON(JROF,JLEV)=MOD(PI+SIGN(1.,ZYY)*(ACOS(ZZW)-PI),PDEPI)

            IF (KROT.EQ.1) THEN

              ZDECO =1./(1.+PCOPHI(JROF,JLEV))
              Z1ST  =1./ZCOSLR

              PO(JROF,JLEV)=(PGSQM2(JROF)*ZCOSLR
     &         +(1.+PGEMU(JROF)*PSINLA(JROF,JLEV))
     &         *PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
              PQ(JROF,JLEV)=-(PGEMU(JROF)+PSINLA(JROF,JLEV))
     &         *(PSINCO(JROF,JLEV)*Z1ST)*ZDECO

            ENDIF
          ENDDO
        ENDDO


      ELSEIF(KSTTYP.EQ.2) THEN

!        POLE STRETCHING AND TILTING.

        ZPSLAP = PMUCEN
        ZPCLAP = SQRT(1.-PMUCEN*PMUCEN)
        ZPSLOP = SIN(PLOCEN)
        ZPCLOP = COS(PLOCEN)

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            ZZY   = PGESLO(JROF)*PCOSCO(JROF,JLEV)+
     &       PGECLO(JROF)*PSINCO(JROF,JLEV)
            ZZX   = PGECLO(JROF)*PCOSCO(JROF,JLEV)-
     &       PGESLO(JROF)*PSINCO(JROF,JLEV)
            ZCOSL2= ZZY*ZZY+ZZX*ZZX
            ZCOSLR= SQRT(ZCOSL2)
            ZCOSLR= MAX(ZEPS,ZCOSLR)
            ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
            ZZP   = ZPSLAP*PSINLA(JROF,JLEV)+ZPCLAP*ZZZ
            ZDI= 1./(PC2P1-PC2M1*ZZP)
            ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
            ZXX   = PDSTRET*ZDI
     &       *(ZPCLAP*PSINLA(JROF,JLEV)-ZPSLAP*ZZZ)
            ZYYY=ZYY
            ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
            ZCOSLA= MAX(ZEPS,ZCOSLA)
            ZSINLA=-(PC2M1-PC2P1*ZZP)*ZDI
            ZMU   = MAX(-1.,MIN(1.,ZSINLA))
            ZZW   = MAX(-1.,MIN(1.,ZXX/ZCOSLA))

            PLAT(JROF,JLEV)=ASIN(ZMU)
            PLON(JROF,JLEV)=MOD(PI+SIGN(1.,ZYY)*(ACOS(ZZW)-PI),PDEPI)

            IF (KROT.EQ.1) THEN

              ZDECO =1./(1.+PCOPHI(JROF,JLEV))
              Z1ST  =1./ZCOSLR
              Z1STT =Z1ST/ZCOSLA

              ZP = (PGSQM2(JROF)*ZCOSLR
     &         +(1.+PGEMU(JROF)*PSINLA(JROF,JLEV))
     &         *PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
              ZQ =-(PGEMU(JROF)+PSINLA(JROF,JLEV))
     &         *(PSINCO(JROF,JLEV)*Z1ST )*ZDECO
              ZCA=PDSTRET*ZDI*(ZPSLAP*ZCOSL2
     &         -ZPCLAP*PSINLA(JROF,JLEV)*ZZZ)*Z1STT
              ZSA=-ZYYY*ZPCLAP*Z1STT
              PO(JROF,JLEV)=ZP*ZCA+ZQ*ZSA
              PQ(JROF,JLEV)=ZQ*ZCA-ZP*ZSA


            ENDIF
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LARCHE


