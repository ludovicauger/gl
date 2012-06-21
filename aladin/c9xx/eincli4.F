      SUBROUTINE EINCLI4


      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,SVEG     ,
     &            SFCZ0    ,STHER    ,SALBN    ,SALBX    ,SRSMN    ,
     &            SRSMX    ,SZZ0U    ,SZZ0D
      USE YOMCST   , ONLY : RG
      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
     &                     ,NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *EINCLI4*

!     PURPOSE
!     -------

!     This routine calculates monthly climatological fields.

!**   INTERFACE
!     ---------

!     CALL EINCLI4

!     METHOD
!     ------

!     This routine calculates 6 monthly fields :
!     - fraction of vegetation cover (1)
!     - g*cinetic roughness length   (2)
!     - albedo                       (3)
!     - leaf area index              (4)
!     - minimum surface resistance   (5)
!     - g*thermal roughness length   (6)
!     - g*cinetic roughness length : contribution from vegetation (7)
!     The target grid is a regular grid (geographical or in plane projection)
!     with possible rotation of the pole.

!     Input data are global, and coming from units 11 to 15 :
!     ALL input fields are organized from 0 to 360 deg in longitude
!                                    from N to S in latitude
!     - fraction of vegetation cover                (file veg_GL, unit 11)
!     - roughness length of vegetation              (file z0v_Gl, unit 12)
!     - albedo of vegetation                        (file alv_Gl, unit 13)
!     - leaf area index                             (file lai_GL, unit 14)
!     - minimum surface resistance                  (file rsm_GL, unit 15)
!     or from fixed climatological fields :
!     - maximum vegetation fraction        (initial value of 1)
!     - bare ground albedo (complementary) (------- ----- -- 2)
!     - g*roughness length of topography   (------- ----- -- 3)
!     - land use type
!     Fields are calculated with a mask, taking into account missing data.
!     A 4-point interpolation operator is used for all fields. The values on
!     the Gaussian grid are the averages of the values in the boxes (a box is
!     a part of the subgrid corresponding to a point of the Gaussian grid).
!     Ln(z0) and LAI/Rsmin are interpolated rather than z0 and Rsmin.
!     The fraction of vegetation cover is weighted by the fraction of land.
!     Vegetation characteristics are taken into account only as long as the
!     fraction of vegetation cover keeps significant.
!     The ratio of thermal to cinetic roughness length is fixed to 1/10 .
!     Coherence between fields computed in EINCLI1,EINCLI2,EINCLI3 and EINCLI4 
!     is checked. The output fields are added to or modified in the ARPEGE file.

!     EXTERNALS
!     ---------

!     CCHIEN
!     EGEO923
!     EINTER8
!     EINTER10
!     EBIEN
!     ELECI
!     FA-LFI package (FAITOU,LFILAF,FAIRME)
!     ECHK923

!     AUTHORS
!     -------

!     L. Gerard 3/06/1997 from INCLI4 and EINCLIC

!     MODIFICATIONS
!     -------------
!     D. Giard & G. Radnoti 04/09/97 : case of no missing data over the domain
!     D. Giard 97-10-16 roughness length from vegetation and urbanisation
!     D. Giard 97-11-07 call to EGEO923
!     D. Giard 97-12-12 call to ECHK923
!     E. Bazile 98-03-04 : Use the final land-sea mask in EINTER10
!     P. Le Moigne 98-04-02 : Modify intersection between mask and domain.
!     P. Le Moigne 98-05-14 : new way of reading binary data.
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to 
!                     the new EBICLI subroutine for biperiodicisation & writing

#endif
      IMPLICIT LOGICAL(L)
!------------------------------------------------------------------------
! Additional Parameters:
!------------------------------------------------------------------------
#ifdef DOC
! JPNVAR + 2: number of fields to be derived (monthly surface characteristics)
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif
      PARAMETER(JPNVAR=5,JPBX=2,JPBY=2)

!------------------------------------------------------------------------
! INCLUDES
!------------------------------------------------------------------------

!------------------------------------------------------------------------
! LOCALS
!------------------------------------------------------------------------
! Input grid geometry:
      REAL ZALV(NDATX,NDATY),ZLAI(NDATX,NDATY),ZRSM(NDATX,NDATY)
     &    ,ZVEG(NDATX,NDATY),ZZ0V(NDATX,NDATY)
! ZFLD needs 2 empty rows / columns at each border for interpolation routines:
      REAL ZFLD(NDATX+2*JPBX,NDATY+2*JPBY,JPNVAR,2)
! Final grid geometry (C+I):
      REAL ZRES((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),-3:JPNVAR+2)
     &    ,ZCMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNVAR,2)
     &    ,ZCMS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNVAR,2)
! Total grid (C+I+E) for EBICLI
      REAL ZEXT(NDLON*NDGL,0:JPNVAR+2) 
      REAL ,ALLOCATABLE :: ZAUX(:)
      CHARACTER CLPREF(-3:JPNVAR+2)*8,CLSUFF(-3:JPNVAR+2)*12
      CHARACTER CLFORM*12,CLNOMC*16,CLNOMF*10
      LOGICAL LLBIP(0:JPNVAR+2),LLWRI(0:JPNVAR+2)
      INTEGER INIVL(0:JPNVAR+2)
!
!------------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Dimensions for data and interpolation.

      ICO=NPINT*NPINT
! initial grid:
      IDATX=NDATX+2*JPBX
      IDATY=NDATY+2*JPBY
! final grid:
      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1
      ITFING=IXFING*IYFING

      ZEPS=0.1

!     1.2 Type of data files.

      IF (LIEEE) THEN
        CLFORM='UNFORMATTED'
      ELSE
        CLFORM='FORMATTED'
      ENDIF

!     1.3 Geometry : initialize YEMCLI and YOMDIL

      CALL EGEO923

!     1.4 Final biperiodization and writing

      DO J=0,JPNVAR+2
        LLBIP(J)=.TRUE.
        LLWRI(J)=.TRUE.
        INIVL(J)=0
      ENDDO
      LLBIP(0)=.FALSE.
      LLWRI(0)=.FALSE.

      DO JC=0,JPNVAR+2
        DO J=1,NDGL*NDLON
          ZEXT(J,JC)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!     2. READING DATA.
!        -------------

      IF (LIEEE) THEN
        ALLOCATE (ZAUX(NDATX*NDATY))
      ENDIF

!    2.1 Datasets

      OPEN(UNIT=11,FILE='veg_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(11)ZAUX
        DO JJ=NDATY,1,-1
          DO J=1,NDATX
            IZ=J+(NDATY-JJ)*NDATX
            ZVEG(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(11,*) ((ZVEG(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
      ENDIF
      CLOSE(11) 

      OPEN(UNIT=12,FILE='z0v_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(12)ZAUX
        DO JJ=NDATY,1,-1
          DO J=1,NDATX
            IZ=J+(NDATY-JJ)*NDATX
            ZZ0V(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(12,*) ((ZZ0V(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
      ENDIF
      CLOSE(12) 

      OPEN(UNIT=13,FILE='alv_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(13)ZAUX
        DO JJ=NDATY,1,-1
          DO J=1,NDATX
            IZ=J+(NDATY-JJ)*NDATX
            ZALV(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(13,*) ((ZALV(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
      ENDIF
      CLOSE(13) 

      OPEN(UNIT=14,FILE='lai_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(14)ZAUX
        DO JJ=NDATY,1,-1
          DO J=1,NDATX
            IZ=J+(NDATY-JJ)*NDATX
            ZLAI(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(14,*) ((ZLAI(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
      ENDIF
      CLOSE(14) 

      OPEN(UNIT=15,FILE='rsm_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(15)ZAUX
        DO JJ=NDATY,1,-1
          DO J=1,NDATX
            IZ=J+(NDATY-JJ)*NDATX
            ZRSM(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(15,*) ((ZRSM(J,JJ),J=1,NDATX),JJ=NDATY,1,-1)
      ENDIF
      CLOSE(15) 

      IF (LIEEE) THEN
        DEALLOCATE (ZAUX)
      ENDIF

!    2.2 Arpege file (land use type, initial values for some fields)

      INUM=3
      IREP=0
      IARI=0
      IARP=27
      IMES=1
      CLNOMF='Const.Clim'
      CLNOMC='Const.Clim.Surfa'
      LLIMST=.TRUE.

      IINF=-1
      ZEPS=1.E-10

      INIV=0

      CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &            IMES,IARP,IARI,CLNOMC)
      CALL CCHIEN(CLNOMC,INUM,IINF)

      CLSUFF(-3)='PROP.URBANIS'
      CLSUFF(-2)='PROP.TERRE  '
      CLSUFF(-1)='IND.VEG.DOMI'
      CLSUFF( 0)='IND.TERREMER'
      CLSUFF( 1)='PROP.VEGETAT'
      CLSUFF( 2)='Z0.FOIS.G   '
      CLSUFF( 3)='ALBEDO      '

! Reload fields on C+I

      DO J=-3,3
        CLPREF(J)='SURF    '
        CALL ELECI(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),NULOUT)
      ENDDO
      DO J=1,ITFING
        ZRES(J,0)=1.-ZRES(J,0)
      ENDDO

! Reload land-sea mask on C+I+E domain for EBICLI

      CALL FACILE(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),ZEXT(1,0),.FALSE.)

!     ------------------------------------------------------------------

!     3. INTERPOLATION OF FIELDS.
!     ---------------------------


!     3.1 Definition of masks and fields

      LLNOVEG=.FALSE.
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IX=J -JPBX
          IY=JJ-JPBY
!  Vegetation fraction
          IF (ZVEG(IX,IY).LE.SMANQ) THEN
            ZFLD(J,JJ,1,1)= 1.
          ELSE
            ZFLD(J,JJ,1,1)= 0.
          ENDIF
          ZFLD(J,JJ,1,2)= ZVEG(IX,IY)
          LLNOVEG= ZVEG(IX,IY).LT.SVEG
!  Roughness length
          IF ( LLNOVEG .OR. (ZZ0V(IX,IY).LT.ZEPS) ) THEN
            ZFLD(J,JJ,2,1)= 1.
            ZFLD(J,JJ,2,2)= SMANQ -1.
          ELSE
            ZFLD(J,JJ,2,1)= 0.
            ZFLD(J,JJ,2,2)= LOG(ZZ0V(IX,IY))
          ENDIF
!  Albedo
          IF ( LLNOVEG .OR. (ZALV(IX,IY).LE.SMANQ) ) THEN
            ZFLD(J,JJ,3,1)= 1.
          ELSE
            ZFLD(J,JJ,3,1)= 0.
          ENDIF
          ZFLD(J,JJ,3,2)= ZALV(IX,IY)
!  Leaf area index and minimum surface resistance
          IF ( LLNOVEG .OR.
     &     (ZLAI(IX,IY).LE.SMANQ) .OR. (ZRSM(IX,IY).LT.ZEPS) ) THEN
            ZFLD(J,JJ,4,1)= 1.
            ZFLD(J,JJ,5,1)= 1.
            ZFLD(J,JJ,4,2)= SMANQ -1.
            ZFLD(J,JJ,5,2)= SMANQ -1.
          ELSE
            ZFLD(J,JJ,4,1)= 0.
            ZFLD(J,JJ,5,1)= 0.
            ZFLD(J,JJ,4,2)= ZLAI(IX,IY)
            ZFLD(J,JJ,5,2)= ZLAI(IX,IY)/ZRSM(IX,IY)
          ENDIF
        ENDDO
      ENDDO

!     3.2 Interpolation of masks (missing or suspect data)

      IFLD=JPNVAR
      CALL EINTER8(ZFLD(1,1,1,1),IDATY,IDATX,IFLD,ZCMP(1,1,1),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!     3.3 Interpolation of fields, each with its own mask

      IFLD=1
      DO JF=1,JPNVAR
!  Intersection between mask and domain
        IMSKR=0
        IMSKI=0
        DO J=1,ITFING
          IF (ZCMP(J,JF,1).GT.0.) IMSKR=IMSKR+1
          IF (ZCMP(J,JF,1).GT.1.-ZEPS) IMSKI=IMSKI+1
        ENDDO
!  No mask over the ALADIN domain : interpolation of data without mask
        IF (IMSKR.EQ.0) THEN
          WRITE(NULOUT,'('' NO EFFECTIVE MASK - FIELD'',I2)') JF
          CALL EINTER8(ZFLD(1,1,JF,2),IDATY,IDATX,IFLD,ZCMP(1,JF,2),
     &     IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)
!  No available data over the ALADIN domain
        ELSEIF (IMSKI.EQ.ITFING) THEN
          CALL ABOR1(' EINCLI4 : NO AVAILABLE DATA FOR THIS AREA !')
!  Standard case : interpolation of data with a mask
        ELSE
          CALL EINTER10(ZFLD(1,1,JF,2),IDATY,IDATX,IFLD,ZCMP(1,JF,2),
     &     ZCMS(1,JF,2),IYFING,IXFING,ITFING,EDELX,EDELY,
     &     NPINT,ICO,NULOUT,ZFLD(1,1,JF,1),
     &     ZCMP(1,JF,1),ZRES(1,0),ZCMS(1,JF,1),SMASK)
        ENDIF
      ENDDO

!     3.4 Modification (1-3) or creation (4-6) of ARPEGE fields

      DO J=1,ITFING

!  First define initial value

!  Vegetation fraction
        IF (ZCMP(J,1,2).LE.SMANQ) THEN
          ZV= ZCMS(J,1,2)
        ELSE
          ZV= ZCMP(J,1,2)
        ENDIF
        ZVI= MAX(0.,MIN(1.,ZV))
        ZV= MIN(ZRES(J,1),ZVI*ZRES(J,-2))
!  Roughness length
        IF (ZCMP(J,2,2).LE.SMANQ) THEN
          Z0= ZCMS(J,2,2)
        ELSE
          Z0= ZCMP(J,2,2)
        ENDIF
        Z0= EXP(Z0)
!  Albedo
        IF (ZCMP(J,3,2).LE.SMANQ) THEN
          ZA= ZCMS(J,3,2)
        ELSE
          ZA= ZCMP(J,3,2)
        ENDIF
        ZA= MAX(0.,ZA)
!  Leaf area index
        IF (ZCMP(J,4,2).LE.SMANQ) THEN
          ZL= ZCMS(J,4,2)
        ELSE
          ZL= ZCMP(J,4,2)
        ENDIF
        ZL= MAX(0.,ZL)
!  Minimum surface resistance
        IF (ZCMP(J,5,2).LE.SMANQ) THEN
          ZR= ZCMS(J,5,2)
        ELSE
          ZR= ZCMP(J,5,2)
        ENDIF
        ZR= ZL/MAX(ZR,ZEPS)

!  Set values over sea (no vegetation, albedo and roughness unchanged)

        IV= NINT(ZRES(J,-1))
        IF (IV.EQ.NTPMER) THEN
          ZRES(J,1)= 0.
          ZRES(J,4)= 0.
          ZRES(J,5)= SRSMX
          ZRES(J,6)= ZRES(J,2)
          ZRES(J,7)= 0.
        ELSE

!  Correct if vegetation cover is not significant

          IF ((IV.EQ.NTPGLA).OR.(ZVI.LT.SVEG)) THEN
            ZV= 0. 
            Z0= 0. 
            ZA= 0. 
            ZL= 0. 
            ZR= SRSMX
          ENDIF

!  Residual roughness length :
!  contributions from vegetation, urban areas and desert ; scaling

          ZU= MAX(0.,MIN(1.-ZV,ZRES(J,-3)))
          Z0= SFCZ0*RG*( ZV*Z0 + ZU*SZZ0U + (1.-ZU-ZV)*SZZ0D )

!  Final values

          ZRES(J,1)= ZV
          ZRES(J,2)= SQRT(ZRES(J,2)**2 + Z0**2)
          ZRES(J,3)= MIN(SALBX,MAX(SALBN,(1.-ZV)*ZRES(J,3)+ZV*ZA))
          ZRES(J,4)= ZL
          ZRES(J,5)= MIN(SRSMX,MAX(SRSMN,ZR))
          ZRES(J,6)= ZRES(J,2)*STHER
          ZRES(J,7)= Z0
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!     4. BIPER + WRITING FIELDS IN CLIM FILE
!     --------------------------------------

      CLPREF(4)='SURF    '
      CLPREF(5)='SURF    '
      CLPREF(6)='SURF    '
      CLPREF(7)='SURF    '
      CLSUFF(4)='IND.FOLIAIRE'
      CLSUFF(5)='RESI.STO.MIN'
      CLSUFF(6)='GZ0.THERM   '
      CLSUFF(7)='Z0VEG.FOIS.G'

      DO JC=1,JPNVAR+2
        DO J=1,ITFING
          ZEXT(J,JC)=ZRES(J,JC)
        ENDDO
      ENDDO

!*      DO J=1,JPNVAR+2
!*        CALL EBIEN(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),NULOUT)
!*      ENDDO

      IFLD=JPNVAR+3
      CALL EBICLI(IFLD,INIVL,CLPREF(0),CLSUFF(0),INUM,ZEXT,LLBIP,LLWRI)

      CALL ECHK923(INUM)

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EINCLI4
