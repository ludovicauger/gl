      SUBROUTINE EINCLI1


      USE YEMDIM   , ONLY : NBZONG   ,NBZONL
      USE YOMCST   , ONLY : RPI      ,RA       ,RG
      USE YOMCLA   , ONLY : NFLIS    ,NLISSR   ,FACZ0    ,FENVN    ,
     &            LNORO    ,LNLSM    ,LNEWORO  ,LNEWORO2 ,LKEYF
      USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,SMASK    ,
     &              SZZ0N    ,SZZ0M    ,NGLOBX   ,NGLOBY
      USE YEMCLI   , ONLY : NILCLI1  ,NILCLI2  ,NJLCLI1  ,NJLCLI2
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NFLEV    ,NMSMAX   ,NSMAX    ,NSEFRE   ,
     &            NSPEC2
      USE YOMGEM   , ONLY : NSTAGP   ,VALH     ,VBH      ,NBDYSZ   ,
     &            VP00
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,
     &            ELX      ,ELY      ,EXWN     ,EYWN     ,EBETA    ,
     &            LMAP     ,LBIPX    ,LBIPY
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLAP   , ONLY : NSPINDX
      USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV

#ifdef DOC
!**** *EINCLI1*

!     PURPOSE.
!     --------

!     This routine calculates first 7 fixed fields :
!      .land(1)/water(0) mask,
!      .surface geopotential (grid point and spectral)
!        -including enveloppe effect, if asked-,
!      .G times the standard deviation of the orography,
!      .the anisotropy coefficient
!      .the direction of principal axis of topography (in radian),
!      .G times the roughness length of bare surface
!        -with the possibility of scaling it by an arbitrary parameter-,
!      .the fraction of land.
!      .the fraction of urbanization.
!       The target grid is a regular grid(geographical or in plan-projection)
!     with rotation of the pole(if asked)
!     Input data are coming from the *MANU* type files, based on GLOBE data
!     ALL input fields are organized from 0 to 360 deg in longitude
!                                    from N to S in latitude

!**   INTERFACE.
!     ----------

!     CALL EINCLI1

!     METHOD.
!     -------

!     The *MANU* dataset is read on units 31-39.
!     A subgrid of the final grid is introduced, and a value on this subgrid
!     is the value of the nearest point on the initial grid.
!     The values on the final grid are the averages of the values in the 
!     boxes (a box is the part of the subgrid corresponding to a point of the
!     final grid).
!     The 7 "fixed" output fields are written on unit n=41 (one output file).

!     EXTERNALS.
!     ----------
!      ABOR1
!      EBIEN
!      EGEO923
!      EINTER1
!      ELISLAP
!      EREESPESM
!      ERELSPE
!      ESPEREESM
!      ETIBIHI
!      GTOPTX2
!      GTOPTXY
!      GTOPTY2
!      LOCMAXI (LOCMAXP)
!      RELNEW
!      FA-LFI package (FACADE,FAITOU,FANDAR,FAVEUR,FAGOTE,FAIENC,LFILAF,FAIRME)

!     AUTHORS.
!     --------

!      L. GERARD 97-05-26 from INCLI1 and E. Cordoneanu's EINCLIA

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------
!     D. Giard 97-11-07 : call to EGEO923
!     D. Giard 98-01-22 : correction for spectral fit
!     P. Le Moigne 98-06-04 : no spectral fit if spectral orography
!                             is read from external file. 
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to 
!                     the new EBICLI subroutine for biperiodicisation & writing
!     N.Pristvo & M.EL ABED 98-11-30: Support Not Global Grid (From  E. Cordoneanu's Version) 

#endif
      IMPLICIT LOGICAL (L)

! Input geometry:
      REAL,ALLOCATABLE :: ZVA (:,:)
      INTEGER*2 IARRAY16(NDATX)
      INTEGER IARRAY32(NDATX)
      CHARACTER*1 CARRAY(NDATX)
! Output geometry (C+I):
      REAL ZS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),14)
! Output array (C+I+E)
      REAL ZWP(0:NDLSM,NDGSA:NDGEN),ZWR(NDLON*NDGL),ZEXT(NDLON*NDGL,8)
! Spectral array
      REAL ZRNM(NSPEC2)
! Cadre and Writing Setup
      REAL ZSINLA(NDGNH+1)
      INTEGER INIP(NDGL+2),INOZPA(NDGNH+1),IDATEF(11),INIVL(8)
      CHARACTER CLNOMC*16,CLNOMF*10,CLPREF(0:9)*8,CLSUFF(0:9)*12
      LOGICAL LLBIP(8),LLWRI(8)

!----------------------------------------------------------------------

!     1. SET INITIAL VALUES 
!        ------------------

!     1.1 Constants.

      ZEPS=1.E-06

      DO J=1,NBDYSZ
        XREV(J) = 0.
      ENDDO

      DO JC=1,8
        DO J=1,NDGL*NDLON
          ZEXT(J,JC)= 0.
        ENDDO
      ENDDO

      DO JJ=NDGSA,NDGEN
        DO J=0,NDLSM
          ZWP(J,JJ)= 0.
        ENDDO
      ENDDO

!     1.2 Dimensions for data interpolation

! Original grid: NDATX x NDATY
      IDATX=NDATX
      IDATY=NDATY
      ITN=NDATX*NDATY
! Final grid:
      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1
      ITFING=IXFING*IYFING
! number of fields to interpolate:
      IFLD=1
! NPINT: size of the interpolation boxes
      ICO=NPINT*NPINT

!     1.3 Geometry : initialize YEMCLI and YOMDIL

      CALL EGEO923

!     1.4 Fields description for biperiodization and writing

      IJJ1=NJLCLI1
      IJJ2=NJLCLI2
      IJI1=NILCLI1
      IJI2=NILCLI2
! Smoothing of orography
      DO JLOOP = 1,NLISSR
        CALL ELISLAP(ZS(1,2),IYFING,IXFING,ITFING,ZS(1,1),SMASK)
      ENDDO

      CLPREF( 0)='SPECSURF'
      CLPREF( 1)='SURF    '
      CLPREF( 2)='SURF    '
      CLPREF( 3)='SURF    '
      CLPREF( 4)='SURF    '
      CLPREF( 5)='SURF    '
      CLPREF( 6)='SURF    '
      CLPREF( 7)='SURF    '
      CLPREF( 8)='SURF    '
      CLPREF( 9)='SURF    '
      CLSUFF( 0)='GEOPOTEN    '
      CLSUFF( 1)='IND.TERREMER'
      CLSUFF( 2)='ET.GEOPOTENT'
      CLSUFF( 3)='VAR.GEOP.ANI'
      CLSUFF( 4)='VAR.GEOP.DIR'
      CLSUFF( 5)='Z0REL.FOIS.G'
      CLSUFF( 6)='PROP.TERRE  '
      CLSUFF( 7)='PROP.URBANIS'
      CLSUFF( 8)='Z0.FOIS.G   '
      CLSUFF( 9)='GEOPOTENTIEL'

!* Previous ordering for CLSUFF(0-9) (as for ZS)
!* 'GEOPOTEN    ','IND.TERREMER','GEOPOTENTIEL','ET.GEOPOTENT','VAR.GEOP.ANI'
!* 'VAR.GEOP.DIR','Z0REL.FOIS.G','PROP.TERRE  ','PROP.URBANIS','Z0.FOIS.G   '

      DO J=1,8
        LLBIP(J)=.TRUE.
        LLWRI(J)=.TRUE.
        INIVL(J)=0
      ENDDO

!     ------------------------------------------------------------------
!*
!     2. READING DATA.
!        -------------

!     2.1 Read *MANU* tape.

      OPEN(31, FILE='Water_Percentage', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=NDATX)

      OPEN(32, FILE='Oro_Mean', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=2*NDATX)

      OPEN(33, FILE='Sigma', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=2*NDATX)

      OPEN(34, FILE='Nb_Peaks', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=NDATX)

      OPEN(35, FILE='Urbanisation', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=NDATX)

      OPEN(36, FILE='Dh_over_Dx_Dh_over_Dy', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=4*NDATX)

      OPEN(37, FILE='Dh_over_Dx_square', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=4*NDATX)

      OPEN(38, FILE='Dh_over_Dy_square', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=4*NDATX)

      OPEN(39, FILE='Hmax-HxH-Hmin_ov4', FORM='UNFORMATTED'
     &, ACCESS='DIRECT', RECL=4*NDATX)


!     2.2 Allocate temporary space.

      ALLOCATE ( ZVA (IDATX,IDATY) )

!     ------------------------------------------------------------------

!     3. DATA READING and INTERPOLATION IN MODEL GRID POINTS
!        ---------------------------------------------------

! REMARK: When reading *MANU* fields, we do
!         -a mirror transformation along Y
!	  -a 180 degrees shift in longitude


!    ORIGINAL ATTIBUTIONS of LOCAL ARRAYS ZS:
!    ---------------------------------------
!    ZS1: %w water covered fraction THEN land-sea mask
!    ZS2: mo: mean orography with possible envelope at the end
!    ZS3: mo2: mean squared orography  
!         then V=mo2-mo^2: resolved orog variance
!         then Z0=V+sigma+v1
!    ZS4: sigma**2: small scale (0.5<resol<2.5 deg) orography variance
!         then PGAMA returned by EGANISO(anisot. coeff)
!    ZS5: Z0a = N/s: resolved peak density 
!         then PTHETA returned by EGANISO(princ. direct.)
!    ZS6: z01r small scale (0.5<resol<2.5 deg) peaks roughness 
!         then Z0R orographical roughness or bare surface
!    ZS7: v1: tiny scale (resol<0.5 deg) orography variance 
!         then land fraction (1-%w)
!    ZS8: urb: urbanisation fraction
! Resolved orography covariance tensor:
!    ZS9:  V11: TGCT-11a
!    ZS10: V22: TGCT-22a
!    ZS11: V12: TGT-12a
! Unresolved orography covariance tensor:
!    ZS12: nu11: TGTC11b 
!    ZS13: nu22: TGTC22b
!    ZS14: nu12: TGTC12b

!   1 fraction of water covered area: ZS1=%w

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(31,REC=JA)CARRAY
        DO JI=1,NDATX
          I8=ICHAR(CARRAY(JI))
          ZVA(JI,JJ)=REAL(I8)/100.
        ENDDO
      ENDDO
      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,1),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   2 mean orography: ZS2=mo

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(32,REC=JA)IARRAY16
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY16(JI))
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,2),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

! Now compute derived fields from mean orography:

!   3 square mean orography: ZS3=mo2

      DO JJ=1,NDATY
        DO JI=1,NDATX
          ZVA(JI,JJ)=ZVA(JI,JJ)*ZVA(JI,JJ)
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,3),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   5 orographical roughness length (part one): ZS5=Z0a
!      N/s=original grid resolved peaks density in finer grid mesh
!  Search for local maxima: ZVA becomes 1 at local max, 0 elsewhere.

      CALL LOCMAXI(IDATY,IDATX,ZVA)
!     CALL LOCMAXP(IDATY,IDATX,ZVA)

      ZCV=RPI/REAL(NGLOBY)
      ZCM=2*RPI*RA**2/REAL(NGLOBX)
      DO JJ=IJJ1,IJJ2
! ZSURF is the surface of a mesh in the original (long-lat) grid:
        ZSURF=ZCM*(COS(ZCV*(JJ-1))-COS(ZCV*JJ))
        DO JI=1,NDATX
          ZVA(JI,JJ-IJJ1+1)=ZVA(JI,JJ-IJJ1+1)/ZSURF
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,5),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   4 sigma orography standard deviation (part two): ZS4=sigma**2
!     la variance du relief 2.5>resol>0.5 

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(33,REC=JA)IARRAY16
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY16(JI))
          ZVA(JI,JJ)=ZVA(JI,JJ)*ZVA(JI,JJ)
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,4),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   6 n=nb_peaks: ZS6=z01r= sqrt(n/s) * sigma

      ZCV=RPI/REAL(NGLOBY)
      ZCM=2*RPI*RA**2/REAL(NGLOBX)
      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        JS=JJ+IJJ1-1
        ZSURF=ZCM*(COS(ZCV*(JS-1))-COS(ZCV*JS))
        READ(34,REC=JA)CARRAY
        DO JI=1,NDATX
          I8=ICHAR(CARRAY(JI))
          ZVA(JI,JJ)=ZVA(JI,JJ)*SQRT(REAL(I8)/ZSURF)
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,6),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  7 small scale orography variance ZS7=v1=(hmax-h)(h-hmin)/4 
!    variance du relief non resolu: relief de resolution <0.5 degres
!    UP TO NOW plays a role only when computing the total orographical variance.
      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(39,REC=JA)IARRAY32
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY32(JI))
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,7),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   8 urbanisation fraction: ZS8=urb

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(35,REC=JA)CARRAY
        DO JI=1,NDATX
          I8=ICHAR(CARRAY(JI))
          ZVA(JI,JJ)=REAL(I8)/100.
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,8),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   9 TGCT-11 (part one): (dh/dx)^2: ZS9=V11

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(32,REC=JA)IARRAY16
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY16(JI))
        ENDDO
      ENDDO

      CALL GTOPTX2(IDATY,IDATX,IJJ1,ZVA)
      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,9),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!   10 TGCT-22 (part one): (dh/dy)^2: ZS10=V22

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(32,REC=JA)IARRAY16
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY16(JI))
        ENDDO
      ENDDO

      CALL GTOPTY2(IDATY,IDATX,ZVA)
      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,10),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  11 TGCT-12 (part one): (dh/dx)(dh/dy): ZS11=V12

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(32,REC=JA)IARRAY16
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY16(JI))
        ENDDO
      ENDDO

      CALL GTOPTXY(IDATY,IDATX,IJJ1,IJJ2,ZVA)
      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,11),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  12 TGCT-11 (part two): ZS12=nu11

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(37,REC=JA)IARRAY32
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY32(JI))/1.E06
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,12),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  13 TGCT-22 (part two): ZS13=nu22

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(38,REC=JA)IARRAY32
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY32(JI))/1.E06
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,13),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  14 TGCT-12 (part two): ZS14=nu12

      DO JJ=NDATY,1,-1
        JA=NDATY-JJ+1
        READ(36,REC=JA)IARRAY32
        DO JI=1,NDATX
          ZVA(JI,JJ)=REAL(IARRAY32(JI))/1.E06
        ENDDO
      ENDDO

      CALL EINTER1(ZVA,IDATY,IDATX,ITN,IFLD,ZS(1,14),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!     ------------------------------------------------------------------

!     4. CLOSE FILES AND DEALLOCATE SPACE.
!        ---------------------------------

      CLOSE(31)
      CLOSE(32)
      CLOSE(33)
      CLOSE(34)
      CLOSE(35)
      CLOSE(36)
      CLOSE(37)
      CLOSE(38)
      CLOSE(39)

      DEALLOCATE ( ZVA  )

!     ------------------------------------------------------------------

!     5. FINAL CALCULATIONS AND WRITING.
!        -------------------------------

      DO J=1,ITFING

!     5.1 ZS3= V=mo2-mo^2 resolved orography variance

        ZS(J,3)=ZS(J,3) - ZS(J,2)**2

!     5.2 Calculate TGC Tensor Main dir and anisotropy

! Z1=V11+V22, Z2=nu11+nu22
        Z1=ZS(J, 9)+ZS(J, 10)
        Z2=ZS(J,12)+ZS(J,13)
        IF (Z1.LT.ZEPS) THEN
          ZS(J, 9)=0.
          ZS(J,10)=0.
          ZS(J,11)=0.
        ELSE
! +=V/Z1
          ZS(J,9 )=ZS(J, 9)*ZS(J,3)/Z1
          ZS(J,10)=ZS(J,10)*ZS(J,3)/Z1
          ZS(J,11)=ZS(J,11)*ZS(J,3)/Z1
        ENDIF
        IF (Z2.GE.ZEPS) THEN
! +=sigma/Z2
          ZS(J,9 )=ZS(J, 9)+ZS(J,4)*ZS(J,12)/Z2
          ZS(J,10)=ZS(J,10)+ZS(J,4)*ZS(J,13)/Z2
          ZS(J,11)=ZS(J,11)+ZS(J,4)*ZS(J,14)/Z2
        ENDIF
      ENDDO
! See 5.4 for putting PGAMMA in ZS4, PTHETA in ZS5: too early now !

!     5.3 Calculate the rest

      DO J=1,ITFING
! ZS6= Z0R = z01r + sqrt(N/s) * V 
        ZS(J,6)=ZS(J,6)+SQRT(MAX(0.,ZS(J,5)))*ZS(J,3)
! ZS3=sqrt(V + sigma + v1)=orography std dev
        ZS(J,3)=SQRT(MAX(0.,ZS(J,3)+ZS(J,4)+ZS(J,7)))
! possible addition to yield envelope orography:
        ZS(J,2)=ZS(J,2)+FENVN*ZS(J,3)*(1.-ZS(J,1))
! ZS7 = LAND fraction
        ZS(J,7)=1.0 - ZS(J,1)
! Apply Land-Sea mask on Z0R:  
        IF (ZS(J,1).LE.SMASK) THEN
          ZS(J,6)=MAX(FACZ0*ZS(J,6),SZZ0N)
        ELSE
          ZS(J,6)=SZZ0M
        ENDIF
      ENDDO

!     5.4 Now can put  PGAMMA in ZS4, PTHETA in ZS5:

      CALL EGANISO(ITFING,ZS(1,9),ZS(1,10),ZS(1,11),ZS(1,4),ZS(1,5))

!     5.5 Fit of the orography

      LLFIT=.TRUE.

      IF (LNLSM.AND..NOT.LNORO) THEN
        WRITE(NULOUT,*) ' IF YOU WANT TO IMPORT A NEW LAND-SEA MASK,'
        WRITE(NULOUT,*) ' ASK FOR A NEW OROGRAPHY !!!'
        CALL ABOR1
      ENDIF

      IF (LNORO) THEN

!  In this case another orography and a new land-sea mask -if asked- is used.
!  It is read on an ALADIN file and, after checking the *CADRE*, it undergoes
!  the biperiodicisation and spectral fit if gridpoint orography is read.
        CALL RELNEW(LNLSM,LLFIT,ITFING,ZS(1,2),ZS(1,1))
      ENDIF

! IN ANY CASE, Spectral fit to the orography.
!  The ZS(.,2) field, still in meters, will be overwritten by its spectrally
!  fitted equivalent. The spectral coefficients are in *XRNM*

      IF (LLFIT) THEN
!* Biperiodization.
!*
!*        ZMAXI= -1E30
!*        ZMINI=  1E30
!*        INDEX=0
!*        DO JY=1,IYFING
!*          DO JX=1,IXFING
!*            ZWP(JX+NDLUN-1,JY+NDGUN-1)=ZS(INDEX+JX,2)
!*            IF(ZMAXI.LT.ZS(INDEX+JX,2)) ZMAXI=ZS(INDEX+JX,2)
!*            IF(ZMINI.GT.ZS(INDEX+JX,2)) ZMINI=ZS(INDEX+JX,2)
!*          ENDDO
!*          INDEX=INDEX+IXFING
!*        ENDDO
!*        WRITE(NULOUT,*) 'ARRAY: OROGRAPHY *'
!*        WRITE(NULOUT,*) ' MAXIMUM VALUE: ',ZMAXI
!*        WRITE(NULOUT,*) ' MINIMUM VALUE: ',ZMINI
!*        CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
!*     &               NDGSA,NDGEN,ZWP,LBIPX,LBIPY,NULOUT)
!*        DO JY=1,NDGL
!*          DO JX=1,NDLON
!*            XREV(JX+NSTAGP(JY))=ZWP(JX+NDLUN-1,JY+NDGUN-1)
!*          ENDDO
!*        ENDDO

        DO J=1,ITFING
          ZWR(J)=ZS(J,2)
        ENDDO
	      
        LLBI=.TRUE.
        LLWR=.FALSE.
        INIV= 0
        CALL EBICLI(1,INIV,CLPREF(9),CLSUFF(9),INUM,ZWR,LLBI,LLWR)

        DO JY=1,NDGL
          DO JX=1,NDLON
            XREV(JX+NSTAGP(JY))=ZWR((JY-1)*NDLON+JX)
          ENDDO
        ENDDO

!* Spectral fit.

        IF (LKEYF) THEN
          IF (.NOT.LNEWORO2.AND..NOT.LNEWORO) THEN
  
            CALL EREESPESM(1,1,ZRNM,XREV)
  
            DO JS=1,NSEFRE
              XRNM(JS)=ZRNM(NSPINDX(JS))
            ENDDO

            CALL ESPEREESM(1,1,ZRNM,XREV)

            INDEX=0
            DO JY=1,IYFING
              DO JX=1,IXFING
                ZS(INDEX+JX,2)=XREV(JX+NSTAGP(JY))
              ENDDO
              INDEX=INDEX+IXFING
            ENDDO
          ELSE
            CALL ERELSPE(ITFING,ZS(1,1),ZS(1,2),SMASK)
          ENDIF
        ELSE
          DO JS=1,NSEFRE
            XRNM(JS)=0.
          ENDDO
        ENDIF
      ENDIF

!  Smoothing of roughness lengths.
!  The ZS6 field, still in meters, will be overwritten by its smoothed
!  equivalent. Sea values values will be preserved during the process.

      DO JLOOP = 1,NFLIS
        CALL ELISLAP(ZS(1,6),IYFING,IXFING,ITFING,ZS(1,1),SMASK)
      ENDDO

!     5.6 Translation into final units.

      DO J=1,ITFING
! Land-Sea mask:
        ZS(J,1)=MAX(0.,SIGN(1.,SMASK-ZS(J,1)))
! Mean orography:
        ZS(J,2)=RG*ZS(J,2)
! std dev of orography
        ZS(J,3)=RG*ZS(J,3)
! roughness length of bare surface:
        ZS(J,6)=RG*ZS(J,6)
      ENDDO
! Spectral orography:
      DO JS=1,NSEFRE
        XRNM(JS)=RG*XRNM(JS)
      ENDDO
! Grid-point orography:
      DO J=1,NBDYSZ
        XREV(J)=RG*XREV(J)
      ENDDO

!     5.7 Final writing on ARPEGE files as results.

!  Set-up for ARPEGE files

! CADRE
      CLNOMC='Const.Clim.Surfa'
      ITYPTR=-NMSMAX
      ITRONC=NSMAX
      LLKEEP=.TRUE.

      ZCODIL = 0.
      IF (.NOT.LMAP) ZCODIL = -1.

      DO J=1,NDGNH+1
        INOZPA(J)=0
        ZSINLA(J)=0.
      ENDDO

      DO J=1,NDGL+2
        INIP(J) = 0
      ENDDO

      ZSINLA(1)  = REAL(NROTEQ)
      ZSINLA(2)  = ELONR
      ZSINLA(3)  = ELATR
      ZSINLA(4)  = ELON1
      ZSINLA(5)  = ELAT1
      ZSINLA(6)  = ELON2
      ZSINLA(7)  = ELAT2
      ZSINLA(8)  = ELON0
      ZSINLA(9)  = ELAT0
      ZSINLA(10) = ERPK
      NSOTRP = 0
      ZSINLA(11) = REAL(NSOTRP)
      ZSINLA(12) = REAL(NGIV0)
      ZSINLA(13) = ELX
      ZSINLA(14) = ELY
      ZSINLA(15) = EDELX
      ZSINLA(16) = EDELY
      ZSINLA(17) = EXWN
      ZSINLA(18) = EYWN

      INIP(1) = 10
      INIP(2) = 1
      IF (.NOT.LKEYF) INIP(2) = -1
      INIP(3) = NDLUN
      INIP(4) = NDLUX
      INIP(5) = NDGUN
      INIP(6) = NDGUX
      INIP(7) = NBZONL
      INIP(8) = NBZONG

      CALL FACADE (CLNOMC,ITYPTR,EBETA,0.,0.,ZCODIL,
     &             ITRONC,NDGL,NDLON,INIP(1),INOZPA(1),ZSINLA(1),
     &             NFLEV,VP00,VALH,VBH,LLKEEP)

! Open file
      CLNOMF='Const.Clim'
      IREP=0
      INUM=41
      IMES=1
      INBARI=0
      INBARP=10
      LLNOMM=.TRUE.
      LLERFA=.TRUE.
      LLIMST=.TRUE.

      CALL FAITOU(IREP,INUM,LLNOMM,CLNOMF,'NEW',LLERFA,LLIMST,IMES,
     &            INBARP,INBARI,CLNOMC)

! Set date
      DO J=1,11
        IDATEF(J)=0
      ENDDO
      IDATEF(1)=1
      IDATEF(2)=1
      IDATEF(3)=15
      IDATEF(6)=1

      CALL FANDAR(IREP,INUM,IDATEF)

! Get GRIB options
      IGRIB=0
      IGRIG=0
      IBPDG=0
      IBCSP=0
      ITRON=0
      ILAP=0
      IDMO=0

      CALL FAVEUR(IREP,INUM,IGRIB,IBPDG,IBCSP,ITRON,ILAP,IDMO)

! Write spectral and gridpoint orography (2 fields)

! Change GRIB level of coding to "none"
      CALL FAGOTE(IREP,INUM,IGRIG,IBPDG,IBCSP,ITRON,ILAP,IDMO)
! Grid-point orography
      DO JY=1,NDGL
        DO JX=1,NDLON
          ZWR((JY-1)*NDLON+JX)=XREV(JX+NSTAGP(JY))
        ENDDO
      ENDDO
      LLBI=.FALSE.
      LLWR=.TRUE.
      INIV= 0
      CALL EBICLI(1,INIV,CLPREF(9),CLSUFF(9),INUM,ZWR,LLBI,LLWR)
! Spectral orography
      LLCOSP=.TRUE.
      CALL FAIENC(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),XRNM,LLCOSP)
! Reset previous GRIB options
      CALL FAGOTE(IREP,INUM,IGRIB,IBPDG,IBCSP,ITRON,ILAP,IDMO)

! Write other gridpoint fields (8)

! Transfer to C+I+E arrays
      DO JC=1,8
        IC=JC+1
        IF (JC.EQ.1) IC=1
        IF (JC.EQ.8) IC=6
        DO J=1,ITFING
          ZEXT(J,JC)=ZS(J,IC)
        ENDDO
      ENDDO
! Biperiodization and writing
      CALL EBICLI(8,INIVL,CLPREF(1),CLSUFF(1),INUM,ZEXT,LLBIP,LLWRI)

!*! Write (10 fields)
!*      INIV=0
!*      DO J=1,8
!*! Orography is not packed at all, in order to keep the 2 representations
!*! of this field in spectral agreement.
!*        IF (CLPREF(J).EQ.'SURF'.AND.CLSUFF(J).EQ.'GEOPOTENTIEL') THEN
!*! Change GRIB level of coding to "none"
!*          CALL FAGOTE(IREP,INUM,IGRIG,IBPDG,IBCSP,ITRON,ILAP,IDMO)
!*! Grid-point orography
!*          INDEX=0
!*          DO JY=1,NDGL
!*            DO JX=1,NDLON
!*              ZWR(INDEX + JX) = XREV(JX+NSTAGP(JY))
!*            ENDDO
!*            INDEX = INDEX + NDLON
!*          ENDDO
!*          LLCOSP=.FALSE.
!*          CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZWR ,LLCOSP)
!*! Spectral orography
!*          LLCOSP=.TRUE.
!*          CALL FAIENC(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),XRNM,LLCOSP)
!*! Reset previous GRIB options
!*          CALL FAGOTE(IREP,INUM,IGRIB,IBPDG,IBCSP,ITRON,ILAP,IDMO)
!*        ELSE
!*          CALL EBIEN(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZS(1,J),NULOUT)
!*        ENDIF
!*
!*      ENDDO
!*! At this stage, store field 'Z0REL.FOIS.G' into 'Z0.FOIS.G'
!*      CALL EBIEN(IREP,INUM,CLPREF(9),INIV,CLSUFF(9),ZS(1,6),NULOUT)

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EINCLI1
