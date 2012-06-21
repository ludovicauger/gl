      SUBROUTINE SLADJTR2(KASLB1,KPROMA,KSTART,KPROF,KGLN
     &          ,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG
     &          ,KITER,LDPLANE,LDSETTLS,LDCUTRA
     &          ,LDELTRA
     &          ,PURL05,PVRL05,PURL5,PVRL5
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PDTSA,PDTS62,PDTS22,PDT
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PNORDL,PNORDM
     &          ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &          ,PR5,PS5,PUF5,PVF5)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *SLADJTR2 - semi-LAgrangian scheme:  (adjoint version)
!                Research of the MEdium point on the Sphere (2-d model)

!     Purpose.
!     --------

!     The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!     (Repeat of computations in LARMES2, but useful results are
!     saved at each iteration - used by adjoint of semi-Lagrangian
!     scheme)

!**   Interface.
!     ----------
!        *CALL* *SLADJTR2(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KULOUT  - Output logical unity.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG   - Switch for different discretizations of momentum
!                    equations.
!          KITER   - Number of iterations for computing the medium
!                    point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- switch: .T. = SETTLS two-time-level scheme
!          LDCUTRA - switch: .T. = cubic interpolation to find origin point
!          LDELTRA - switch: .T. = "elegant" algorithm to find origin point
!----------------------trajectory variables-----------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!-----------------------------------------------------------------------
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PDTSA   - (Delta t/a)
!          PDTS62  - (Delta t/a)*(Delta t/a)/6
!          PDTS22  - (Delta t/a)*(Delta t/a)/2
!          PDT     - For leap-frog scheme (three-time level scheme):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!
!        OUTPUT:
!----------------------trajectory variables-----------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
!          PUF5    - interpolated u-component of the wind
!          PVF5    - interpolated v-component of the wind
!-----------------------------------------------------------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls  LARCIN2.
!        Is called by LADINEAD (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!     Original : 99/01/15
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER,INTENT(IN) ::  KASLB1
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KGLN
      INTEGER,INTENT(IN) ::  KGLX
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KDLUN
      INTEGER,INTENT(IN) ::  KDLUX
      INTEGER,INTENT(IN) ::  KDGUN
      INTEGER,INTENT(IN) ::  KDGUX
      INTEGER,INTENT(IN) ::  KULOUT
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KITER
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDSETTLS
      LOGICAL,INTENT(IN) ::  LDCUTRA
      LOGICAL,INTENT(IN) ::  LDELTRA
      REAL,INTENT(IN) :: PURL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PURL5(KPROMA)
      REAL,INTENT(IN) :: PVRL5(KPROMA)
      REAL,INTENT(IN) :: PLSDEPI(KGLN:KGLX)
      REAL,INTENT(IN) :: PLATI(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI0(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI1(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI2(KGLN:KGLX)
      REAL,INTENT(IN) :: PCOLON(KPROMA)
      REAL,INTENT(IN) :: PSILON(KPROMA)
      REAL,INTENT(IN) :: PGEMU (KPROMA)
      REAL,INTENT(IN) :: PGSQM2(KPROMA)
      REAL,INTENT(IN) :: PGECLO(KPROMA)
      REAL,INTENT(IN) :: PGESLO(KPROMA)
      REAL,INTENT(IN) :: PNORDL(KPROMA)
      REAL,INTENT(IN) :: PNORDM(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) :: PCOSCO5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PSINCO5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PSINLA5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PCOPHI5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PR5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PS5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PUF5(KPROMA,KITER)
      REAL,INTENT(OUT) :: PVF5(KPROMA,KITER)

!     LOCAL:
      REAL ZLON5(KPROMA)
      REAL ZLAT5(KPROMA)
      INTEGER IWISA(4)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------


      IWISA(3)=0

      IF (LDCUTRA) THEN
        IWISA(4)=1
      ELSE
        IWISA(4)=0
      ENDIF

      IXLAG(1)=KVLAG
      IXLAG(4)=KWLAG

      IF((LDSETTLS.OR.LDELTRA).AND.(KITER.GT.1)) THEN
        ZDTS22=PDTS22*4
        ZDTSA=PDTSA*2
        ZDTS62=PDTS62*4
        ZDT=PDT*2
      ELSE
        ZDTS22=PDTS22
        ZDTSA=PDTSA
        ZDTS62=PDTS62
        ZDT=PDT
      ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

      DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

!       Computation of the norm of the real wind vector.
!       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "M".
!       If (LDSETTLS=T or LDELTRA=T) and JITER < KITER, 
!       the origin point "O" is computed
!       instead of the medium point "M", and "M" is computed only at
!       the last iteration (JITER = KITER).

        IF (JITER.EQ.1) THEN

          DO JROF=KSTART,KPROF

!             computations on horizontal plans.

            ZNOR25= ( PURL5(JROF)*PURL5(JROF)
     &       +PVRL5(JROF)*PVRL5(JROF) )
            PCOPHI5(JROF,1)=1.-ZDTS22*ZNOR25
            ZSPHSV5          =ZDTSA*(1.-ZDTS62*ZNOR25)
            ZINT5= ( PURL5(JROF)*PNORDL(JROF)
     &       +PVRL5(JROF)*PNORDM(JROF) )*ZSPHSV5
            PSINLA5(JROF,1)= PGEMU(JROF)*PCOPHI5(JROF,1)
     &       -ZINT5*PGSQM2(JROF)
            PCOSCO5(JROF,1)= PGSQM2(JROF)*PCOPHI5(JROF,1)
     &       +ZINT5* PGEMU(JROF)
            PSINCO5(JROF,1)=-( PURL5(JROF)*PNORDM(JROF)
     &       -PVRL5(JROF)*PNORDL(JROF) )*ZSPHSV5

          ENDDO

        ELSE

          DO JROF=KSTART,KPROF

!           ZPU,ZPV are the coordinates of VM in the local repere
!           related to G.

          IF(LDSETTLS) THEN
            ZPU5= 0.5*(PR5(JROF,JITER-1)*PUF5(JROF,JITER-1)
     &       +PS5(JROF,JITER-1)*PVF5(JROF,JITER-1)
     &       +PURL5(JROF)*PNORDM(JROF)
     &       -PVRL5(JROF)*PNORDL(JROF))
            ZPV5=0.5*(-PS5(JROF,JITER-1)*PUF5(JROF,JITER-1)
     &       +PR5(JROF,JITER-1)*PVF5(JROF,JITER-1)
     &       +PURL5(JROF)*PNORDL(JROF)
     &       +PVRL5(JROF)*PNORDM(JROF))
          ELSE
            ZPU5= PR5(JROF,JITER-1)*PUF5(JROF,JITER-1)
     &       +PS5(JROF,JITER-1)*PVF5(JROF,JITER-1)
            ZPV5=-PS5(JROF,JITER-1)*PUF5(JROF,JITER-1)
     &       +PR5(JROF,JITER-1)*PVF5(JROF,JITER-1)
          ENDIF
          ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
          IF (JITER.EQ.KITER) THEN
            PCOPHI5(JROF,JITER) =1.-PDTS22*ZNOR25
            ZSPHSV5      =PDTSA*(1.-PDTS62*ZNOR25)
          ELSE
            PCOPHI5(JROF,JITER) =1.-ZDTS22*ZNOR25
            ZSPHSV5      =ZDTSA*(1.-ZDTS62*ZNOR25)
          ENDIF
          ZINT5             =ZPV5*ZSPHSV5
          PSINLA5(JROF,JITER) = PGEMU(JROF)*PCOPHI5(JROF,JITER)
     &     -ZINT5*PGSQM2(JROF)
          PCOSCO5(JROF,JITER) = PGSQM2(JROF)*PCOPHI5(JROF,JITER)
     &     +ZINT5* PGEMU(JROF)
          PSINCO5(JROF,JITER) =-ZPU5*ZSPHSV5

          ENDDO

        ENDIF

!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".

        IF (JITER.NE.KITER) THEN

!         If (LDSETTLS=T or LDELTRA=T) and JITER < KITER,
!         the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

          IWISA(1)=1
          IWISA(2)=2
          IROT=1

!          Warning: ZUL0,ZVL0,ZCL0,
!                   ZU0,ZV0,ZC0,
!                   ZZUZ0,ZZVZ0,LLQMHW,LLQMHP
!                   are not used in this call of LARCIN2.

          CALL LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &         ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &         ,KBUF,KSTABUF,KBUFP
     &         ,IWISA,IXLAG,IROT,LDPLANE
     &         ,LLQMHW,LLQMHP
     &         ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &         ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &         ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &         ,PCOSCO5(1,JITER),PSINCO5(1,JITER)
     &         ,PSINLA5(1,JITER),PCOPHI5(1,JITER)
     &         ,PURL05,PVRL05
     &         ,ZUL0,ZVL0,ZCL0,ZUL0,ZVL0,ZCL0
     &         ,ZLON5,ZLAT5
     &         ,PR5(1,JITER),PS5(1,JITER)
     &         ,PUF5(1,JITER),PVF5(1,JITER)
     &         ,ZU0,ZV0,ZC0
     &         ,ZZUZ0,ZZVZ0)
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SLADJTR2
