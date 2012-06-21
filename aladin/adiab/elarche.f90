      SUBROUTINE ELARCHE(KPROMA,KSTART,KPROF ,KFLEV ,
     &                   PGEMU ,PGSQM2,PGECLO,PGESLO,
     &                   PIX   ,PJY   ,PO    ,PQ    , 
     &                   POMVRL,POMVRM )                  


      USE YOMDIM   , ONLY : NDGUN    ,NDLUN
      USE YOMDYN   , ONLY : LCORAN
      USE YOMCST   , ONLY : ROMEGA   ,RA
      USE YEMGEO   , ONLY : EDELX    ,EDELY    ,LMAP
      USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,
     &            RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,
     &            RECBETA

#ifdef DOC
!**** *ELARCHE  -  semi-Lagrangian scheme:
!                  research of (lat,lon) coordinates of the
!                  origin point


!     Purpose. 
!     --------
!        Computes the (lat,lon) geographical coordinates of the
!        origin point and then it computes the displacement
!        matrix type "Rochas" (elements p, q, see the general doc
!        on S-L scheme). Optionally it calculates the vectorial
!        product 2 omega x R (Coriolis contribution) at the
!        origin point exactly.          


!**   Interface.
!     ----------

!     *CALL* *ELARCHE(KPROMA,KSTART,KPROF ,KFLEV ,
!    S                PGEMU ,PGSQM2,PGECLO,PGESLO,
!    S                PIX   ,PJY   ,PO    ,PQ    , 
!    S                POMVRL,POMVRM )                  


!     Explicit arguments:
!     -------------------

!     INPUT:
!       KPROMA      - horizontal dimension
!       KSTART      - start of work
!       KPROF       - depth of work
!       KFLEV       - vertical dimension
!       PGEMU       - sinus   of the grid-point geographical latitude
!       PGSQM2      - cosinus of the grid-point geographical latitude
!       PGECLO      - cosinus of the grid-point geographical longitude
!       PGESLO      - sinus   of the grid-point geographical longitude
!       PIX         - x-coordinate of the origin point in the
!                     fractional system (not in metres!)
!       PJY         - y-coordinate of the origin point in the
!                     fractional system (not in metres!)

!     INPUT/OUTPUT:
!       POMVRL      - input : x-coordinate of the "true" origin point 
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF and LCORAN options
!                   - output: x-component of the 2 omega x R
!       POMVRM      - input : y-coordinate of the "true" origin point 
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF and LCORAN options
!                   - output: y-component of the 2 omega x R

!     OUTPUT:
!       PO          - first element of the wind displacement matrix
!       PQ          - second element of the wind displacement matrix

!             W A R N I N G:
!             ==============

!       The output wind rotation matrix (PO,PQ) contains in fact product
!       of two matrices: A * B, A being the "true" (p,q) rotation
!       matrix as described in the documentation, B being the
!       rotation matrix which provides (ug, vg) wind vector (g denotes
!       here for geographic components) starting from the "physical"
!       (that means non reduced!) map wind (u,v) at the origin point.
!       Then "true" (p,q) matrix takes care for displacement of the
!       GEOGRAPHIC wind components between the origin and the final
!       points of the trajectory. The rest of transformation at the
!       final point is done by the rotation matrix back to the "map"
!       north and east later in LAPINE. In total 3 rotation matrices
!       are involved, similarly to stretched and tilted ARPEGE.

!       ELARCHE treats ONLY PLANE(!) geometry, i.e. STEREO/LAMBERT
!       and MERCATOR projections. The LAT/LON spherical LAM 
!       configuration is not yet ready.

!     Implicit arguments:
!     -------------------


!     Method.
!     -------
!       See documentation


!     Externals.
!     ----------
!       Called by LARCIN   


!     Author.
!     -------
!       Radmila Bubnova 


!     Modifications.
!     --------------
!       Original : 31 JANUARY 1996.
!       15 MAY 1996: Radmila Bubnova: adding the 2 omega x R terms
!     -----------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


!     INPUT:
      REAL PGEMU (KPROMA)
      REAL PGSQM2(KPROMA)
      REAL PGECLO(KPROMA)
      REAL PGESLO(KPROMA)
      REAL PIX(KPROMA,KFLEV)
      REAL PJY(KPROMA,KFLEV)
!     INPUT/OUTPUT:
      REAL POMVRL (KPROMA,KFLEV)
      REAL POMVRM (KPROMA,KFLEV)
!     OUTPUT:
      REAL PO (KPROMA,KFLEV)
      REAL PQ (KPROMA,KFLEV)


!        0. Initialization.           
!        ------------------

      ZDLUN   = REAL(NDLUN)
      ZDGUN   = REAL(NDGUN)

      IF (LMAP) THEN

       IF(REGPK.GT.0) THEN

!        1. Lambert/Stereo case.      
!        -----------------------

        ZREGPK  = 1./REGPK
        DO JLEV = 1, KFLEV
          DO JROF = KSTART, KPROF

            IF(LCORAN) THEN
              ZXX = (POMVRL(JROF,JLEV)-ZDLUN-RIPORE)*EDELX
              ZYY = (POMVRM(JROF,JLEV)-ZDGUN-RJPORE)*EDELY
            ELSE                 
              ZXX = (PIX(JROF,JLEV)-ZDLUN-RIPORE)*EDELX
              ZYY = (PJY(JROF,JLEV)-ZDGUN-RJPORE)*EDELY
            ENDIF                
            ZRR2= ZXX**2 + ZYY**2
            ZRR = SQRT(ZRR2)           
            ZAA = (ZRR2*RNOBILE)**ZREGPK

!       * calculation of geographical latitude: sinus and cosinus

            ZSINLAT = (1.-ZAA)/(1.+ZAA)*RHSUD
            ZCOSLAT = SQRT(MAX(0.,1.-ZSINLAT*ZSINLAT))

!       * calculation of geographical longitude

            ZLON    = RLON0R + (ATAN2(ZXX,-ZYY*RHSUD) 
     &       + REBETA)*ZREGPK
            ZSINLON = SIN(ZLON)
            ZCOSLON = COS(ZLON)

!       * calculation of compas                     

            ZNORDX  = - RHSUD*ZXX/ZRR
            ZNORDY  = - RHSUD*ZYY/ZRR

!       * calculation of the matrix (p,q) * the compas matrix

            ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
            ZSINSI  = PGEMU (JROF) * ZSINLAT
            ZCODLAM = PGECLO(JROF) * ZCOSLON   +
     &       PGESLO(JROF) * ZSINLON  
            ZSIDLAM = PGESLO(JROF) * ZCOSLON   -
     &       PGECLO(JROF) * ZSINLON  
            ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM

            ZPP     = (ZCOSCO+(1.+ZSINSI)   *ZCODLAM)/(1.+ZCOPHI)
            ZQQ     = ((PGEMU(JROF)+ZSINLAT)*ZSIDLAM)/(1.+ZCOPHI)

            PO(JROF,JLEV) = ZPP * ZNORDY + ZQQ * ZNORDX
            PQ(JROF,JLEV) =-ZPP * ZNORDX + ZQQ * ZNORDY

!       * calculation of the 2 omega x R vector                

            IF (LCORAN) THEN
              POMVRL(JROF,JLEV)=  2.*ROMEGA*RA*ZCOSLAT*ZNORDY
              POMVRM(JROF,JLEV)= -2.*ROMEGA*RA*ZCOSLAT*ZNORDX
            ENDIF                 

          ENDDO                      

        ENDDO                      

      ELSEIF(REGPK.EQ.0) THEN

!        2. Mercator case.            
!        -----------------

        DO JLEV = 1, KFLEV
          DO JROF = KSTART, KPROF

            IF(LCORAN) THEN
              ZXP = (POMVRL(JROF,JLEV)-ZDLUN)*EDELX
              ZYP = (POMVRM(JROF,JLEV)-ZDGUN)*EDELY
            ELSE                 
              ZXP = (PIX(JROF,JLEV)-ZDLUN)*EDELX
              ZYP = (PJY(JROF,JLEV)-ZDGUN)*EDELY
            ENDIF                

            ZXX = ZXP*RECBETA - ZYP*RESBETA - RIPORE*EDELX
            ZYY = ZXP*RESBETA + ZYP*RECBETA - RJPORE*EDELY
            ZAA = EXP(-2.* RMERCAT*ZYY)              

!       * calculation of geographical latitude: sinus and cosinus

            ZSINLAT = (1.-ZAA)/(1.+ZAA)
            ZCOSLAT = SQRT(MAX(0.,1.-ZSINLAT*ZSINLAT))

!       * calculation of geographical longitude

            ZLON    = RLON0R + ZXX * RMERCAT              
            ZSINLON = SIN(ZLON)
            ZCOSLON = COS(ZLON)

!       * calculation of the matrix (p,q) * the compas matrix

            ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
            ZSINSI  = PGEMU (JROF) * ZSINLAT
            ZCODLAM = PGECLO(JROF) * ZCOSLON   +
     &       PGESLO(JROF) * ZSINLON  
            ZSIDLAM = PGESLO(JROF) * ZCOSLON   -
     &       PGECLO(JROF) * ZSINLON  
            ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM

            ZPP     = (ZCOSCO+(1.+ZSINSI)   *ZCODLAM)/(1.+ZCOPHI)
            ZQQ     = ((PGEMU(JROF)+ZSINLAT)*ZSIDLAM)/(1.+ZCOPHI)

            PO(JROF,JLEV) = ZPP * RECBETA+ ZQQ * RESBETA
            PQ(JROF,JLEV) =-ZPP * RESBETA+ ZQQ * RECBETA

!       * calculation of the 2 omega x R vector                

            IF (LCORAN) THEN
              POMVRL(JROF,JLEV)=  2.*ROMEGA*RA*ZCOSLAT
              POMVRM(JROF,JLEV)=  0.                              
            ENDIF                 

          ENDDO                      

        ENDDO                      

       ENDIF
!
      ELSE

!        3. Academic case.            
!        -----------------

        DO JLEV = 1, KFLEV
          DO JROF = KSTART, KPROF

            PO(JROF,JLEV) = 1.                               
            PQ(JROF,JLEV) = 0.                            

          ENDDO                      

        ENDDO                      

      ENDIF                      

      RETURN
      END SUBROUTINE ELARCHE
