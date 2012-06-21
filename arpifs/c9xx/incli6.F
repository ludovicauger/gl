      SUBROUTINE INCLI6


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMDPHY  , ONLY : NCSS
      USE YOMCT0   , ONLY : NQUAD    ,LRPOLE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCST   , ONLY : RG       ,RTT
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPGLA   ,SMASK    ,SMANQ    ,STR      ,SWR      ,
     &            SALBB    ,SALBM    ,SEMIB    ,SEMIM
      USE YOMPHY1  , ONLY : TMERGL
      USE YOMSTA   , ONLY : RDTDZ1
 
#ifdef DOC
!**** *INCLI6*
!
!     PURPOSE.
!     --------
 
!     This routine calculates :
!    -climatological sea surface temperature
!    -climatological land surface temperature
!    -climatological mean soil temperature
!    -climatological surface moisture
!    -climatological soil moisture
!    -an empirically estimated equivalent water depth snow climatology
 
!**   INTERFACE.
!     ----------
 
!     CALL INCLI6
 
!     METHOD.
!     -------
 
!     EXTERNALS.
!     ----------
 
!     GEO923
!     INTER6
!     INTER8
!     INTER10
!     CHK923
!     POLADD
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN
 
!     AUTHORS.
!     --------
 
!          D. GIARD      SEPTEMBER 1997, from INCLI3, INCLIT and INCLIW
 
!     MODIFICATIONS.
!     --------------
!      D. Giard  22/10/1997 : call to INTER6 for SST (one argument suppressed)
!                             no more interpolation of land-sea mask (for SST)
!      D. Giard  21/11/1997 : relaxation fields equal to deep ones
!      E. Bazile 98-03-03 : Use the final land sea mask in INTER10
!      P. Le Moigne 98-06-09 : optimization under LIEEE switch

#endif
 
      IMPLICIT LOGICAL(L)
#ifdef DOC
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif
      PARAMETER(JPBX=2,JPBY=2)
 
!  Initial and interpolated datasets
      REAL,ALLOCATABLE :: ZITM(:,:),ZREL(:,:),ZMSK(:,:),ZFLD(:,:)
      REAL,ALLOCATABLE :: ZAUX1(:),ZAUX2(:)
!  Interpolated data
      REAL ZCMP((NDGL+2)*NDLON,6),ZXMP(NDGL*NDLON),ZCMS(NDGL*NDLON)
!  Work array
      REAL ZXMS(NDGL*NDLON)
!  ARPEGE fields
      REAL ZLS((NDGL+2)*NDLON),ZGO((NDGL+2)*NDLON),ZIV((NDGL+2)*NDLON)
     &    ,ZAL((NDGL+2)*NDLON),ZEM((NDGL+2)*NDLON)
     &    ,ZTS((NDGL+2)*NDLON),ZTP((NDGL+2)*NDLON)
     &    ,ZWS((NDGL+2)*NDLON),ZWP((NDGL+2)*NDLON),ZSN((NDGL+2)*NDLON)
     &    ,ZLSR((NDGL+2)*NDLON)
!  Geometry
      REAL ZBO(NDGL+1),ZLONG(NDGL),ZMU((NDGL+2)*NDLON),ZSLA(NDGL*NPINT)
     &    ,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
      INTEGER INIP(NDGL+2)
      CHARACTER CLNOMC*16,CLNOMF*16,CLFORM*12
 
!     ------------------------------------------------------------------
 
!     1. SET INITIAL VALUES.
!        -------------------
 
!     1.1 Constants
 
      ZEPS=1.E-6
!  Maximum non-permanent snow value.
      ZNEI4=1000.
!  Permanent snow value on ice cap.
      ZNEI5=10000.
!  Vertical temperature gradient
      ZGST=RDTDZ1/RG
!  Threshold for temperature in presence of snow
      ZTR=RTT+STR
 
!     1.2 Interpolation
 
      ICO=NPINT*NPINT
      INJQ=NDGL*NPINT
      INIQ=NDLON*NPINT
      ILEN=NDGL*NDLON
      ILENT=(NDGL+2)*NDLON
      IDATY=NDATY+2*JPBY
      IDATX=NDATX+2*JPBX
      IPPO=NLOEN(1)
 
!     1.3 ARPEGE and data files
 
      INUM=3
      IMES=1
      IARP=31
      IREP=0
      IARI=0
      CLNOMF='Const.Clim'
      CLNOMC='Const.Clim.Surfa'
      LLIMST=.TRUE.
 
      IINF=-1
      LLPOLE=.TRUE.
      LLCOSP=.FALSE.
 
      IF (LIEEE) THEN
        CLFORM='UNFORMATTED'
      ELSE
        CLFORM='FORMATTED'
      ENDIF
 
!     1.4 Geometry
 
      ILENE=0
      CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)
 
!     ------------------------------------------------------------------
 
!     2. CHECK REQUIRED FIELDS.
!        ----------------------
 
!     2.1 Check new datasets
 
!  Land-Sea mask
      LLTM=.FALSE. 
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='itm_GL',IOSTAT=IOS,EXIST=LLTM,OPENED=LLOP)
      LLTM= LLTM .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Orography*g
      LLRE=.FALSE. 
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='rel_GL',IOSTAT=IOS,EXIST=LLRE,OPENED=LLOP)
      LLRE= LLRE .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Sea Surface Temperature
      LLST=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='sst_GL',IOSTAT=IOS,EXIST=LLST,OPENED=LLOP)
      LLST= LLST .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Land Surface Temperature
      LLTS=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='tsl_GL',IOSTAT=IOS,EXIST=LLTS,OPENED=LLOP)
      LLLST= LLTS .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Mean Land Surface Temperature
      LLTP=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='tpl_GL',IOSTAT=IOS,EXIST=LLTP,OPENED=LLOP)
      LLTP= LLTP .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Superficial soil moisture
      LLWS=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='wsl_GL',IOSTAT=IOS,EXIST=LLWS,OPENED=LLOP)
      LLWS= LLWS .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Mean soil moisture
      LLWP=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='wpl_GL',IOSTAT=IOS,EXIST=LLWP,OPENED=LLOP)
      LLWP= LLWP .AND. (IOS.EQ.0) .AND. .NOT.LLOP
!  Snow cover
      LLSN=.FALSE.
      LLOP=.FALSE.
      IOS= 0
      INQUIRE(FILE='snl_GL',IOSTAT=IOS,EXIST=LLSN,OPENED=LLOP)
      LLSN= LLSN .AND. (IOS.EQ.0) .AND. .NOT.LLOP
 
!     2.2 Control and print
 
      IF (LLST) THEN
        IF (.NOT.LLTM) CALL ABOR1(' INCLI6 : LAND-SEA MASK MISSING !')
      ELSE
        LLTM=.FALSE.
      ENDIF
      IF (LLTS.OR.LLTP) THEN
        IF (.NOT.LLRE) CALL ABOR1(' INCLI6 : OROGRAPHY MISSING !')
      ELSE
        LLRE=.FALSE.
      ENDIF
      IF (.NOT.LSOLV) THEN
        WRITE(NULOUT,'('' ONLY SST CAN BE MODIFIED'')')
        LLTS=.FALSE.
        LLTP=.FALSE.
        LLWS=.FALSE.
        LLWP=.FALSE.
        LLSN=.FALSE.
      ENDIF
      IF (LLTP.AND.NCSS.GT.1) THEN
        WRITE(NULOUT,'('' SEVERAL TEMP. LAYERS IN SOIL : NOT CODED'')')
        LLTP=.FALSE.
      ENDIF
      IF (.NOT.(LLST.OR.LLTS.OR.LLTP.OR.LLWS.OR.LLWP.OR.LLSN))
     &  CALL ABOR1(' INCLI6 : NEW SURFACE FIELDS MISSING !')
 
      WRITE(NULOUT,'('' NEW FIELDS TO BE USED BY INCLI6 :'')')
      IF (LLST) WRITE(NULOUT,'('' SEA SURFACE TEMPERATURE'')')
      IF (LLTS) WRITE(NULOUT,'('' LAND SURFACE TEMPERATURE'')')
      IF (LLTP) WRITE(NULOUT,'('' MEAN LAND SURFACE TEMPERATURE'')')
      IF (LLWS) WRITE(NULOUT,'('' (RELATIVE) SURFACE MOISTURE'')')
      IF (LLWP) WRITE(NULOUT,'('' (RELATIVE) MEAN SOIL MOISTURE'')')
      IF (LLSN) WRITE(NULOUT,'('' SNOW COVER'')')
      IF (LLTS.AND..NOT.LLTP)
     &  WRITE(NULOUT,'('' CAUTION : ONLY Ts IS AVAILABLE !'')')
      IF (LLTP.AND..NOT.LLTS)
     &  WRITE(NULOUT,'('' CAUTION : ONLY Tp IS AVAILABLE -> Ts=Tp'')')
      IF (LLWS.AND..NOT.LLWP)
     &  WRITE(NULOUT,'('' CAUTION : ONLY ws IS AVAILABLE !'')')
      IF (LLWP.AND..NOT.LLWS)
     &  WRITE(NULOUT,'('' CAUTION : ONLY wp IS AVAILABLE -> ws=wp'')')
 
      WRITE(NULOUT,
     & '('' CONTROL FOR SNOW IF Ts,Tp > '',F6.2,''K OR wp < '',F3.2)')
     & ZTR,SWR
      WRITE(NULOUT,'('' 12/4 POINTS INTERPOLATION FOR SST'',
     &               '', WITH LAND-SEA MASK'')')
      WRITE(NULOUT,'('' 4 POINTS INTERPOLATION FOR LAND VARIABLES'',
     &               '', WITH THE MASK OF MISSING DATA'')')
 
!     2.3 Open ARPEGE fields
 
      CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &            IMES,IARP,IARI,CLNOMC)
      CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &           NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &           LRPOLE,NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
      IF (.NOT.LLPOLE) CALL ABOR1(' CLIM. FILES MUST HAVE POLES !')
 
!     2.4 Read ARPEGE fields - surface constants
 
      INIV=0
!  Land-sea mask
      CALL FACILE(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZLS,LLCOSP)
      DO J=1,ILENT
         ZLSR(J)=1.-ZLS(J)
      END DO
!  Orography*g (if required for temperature)
      IF (LLRE.OR.LLST) THEN
        CALL FACILE(IREP,INUM,'SURF',INIV,'GEOPOTENTIEL',ZGO,LLCOSP)
      ENDIF
!  Land-use type (to control snow cover or soil moisture)
      IF (LLWS.OR.LLWP.OR.LLSN) THEN
        CALL FACILE(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZIV,LLCOSP)
      ENDIF
!  Albedo and emissivity (to be modified according to SST)
      IF (LLST.AND.LSOLV) THEN
        CALL FACILE(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZAL,LLCOSP)
        CALL FACILE(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEM,LLCOSP)
      ENDIF
 
!     2.5 Read ARPEGE fields - climatology
 
      INIV=1
      CALL FACILE(IREP,INUM,'SURF',INIV,'TEMPERATURE ',ZTS,LLCOSP)
      CALL FACILE(IREP,INUM,'PROF',INIV,'TEMPERATURE ',ZTP,LLCOSP)
      CALL FACILE(IREP,INUM,'SURF',INIV,'PROP.RMAX.EA',ZWS,LLCOSP)
      CALL FACILE(IREP,INUM,'PROF',INIV,'PROP.RMAX.EA',ZWP,LLCOSP)
      CALL FACILE(IREP,INUM,'SURF',INIV,'RESERV.NEIGE',ZSN,LLCOSP)
 
!     ------------------------------------------------------------------
 
!     3. READ AND INTERPOLATE NEW FIELDS.
!        --------------------------------
 
!     3.1 Land Sea Mask and Sea Surface Temperature
 
 310  IF (.NOT.LLST) GO TO 320
 
      ALLOCATE ( ZITM(IDATX,IDATY) )
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE(ZAUX1(NDATX*NDATY))
        ALLOCATE(ZAUX2(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=11,FILE='itm_GL',FORM=CLFORM)
      OPEN(UNIT=13,FILE='sst_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(11)ZAUX1
        READ(13)ZAUX2
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZITM(J,JJ)=ZAUX1(IZ)
            ZFLD(J,JJ)=ZAUX2(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(11,*)
     &      ((ZITM(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
        READ(13,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(11)
      CLOSE(13)
 
!  Interpolate temperature with land-sea mask (12/4 points)
 
      CALL INTER6(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &            NLOEN(1),ILEN,ZCMP(1,1),ZFLD,ZSLA,ZSLO,ZCLO,
     &            ZITM,ZLS(IPPO+1),SMASK)
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZITM )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
        DEALLOCATE (ZAUX2)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,1),SMASK)
 
!  Move to model height
 
      DO J=1,ILENI
        ZCMP(J,1)=ZCMP(J,1)+ZGST*ZGO(J)
      ENDDO
 
!     3.2 g*Orography
 
 320  IF (.NOT.LLRE) GO TO 330
 
      ALLOCATE ( ZREL(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE(ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=12,FILE='rel_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(12)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZREL(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(12,*)
     &      ((ZREL(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(12)
 
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

!     3.3 Land Surface Temperature
 
 330  IF (.NOT.LLTS) GO TO 340
 
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      ALLOCATE ( ZMSK(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE(ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=14,FILE='tsl_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(14)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(14,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(14)
 
!  Define mask then reduce to sea level before interpolation
 
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ).LE.SMANQ) THEN
            ZMSK(J,JJ)= 1.
          ELSE
            ZMSK(J,JJ)= 0.
          ENDIF
          ZFLD(J,JJ)= ZFLD(J,JJ) - ZGST*ZREL(J,JJ)
        ENDDO
      ENDDO
 
!  Interpolate mask
 
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &              NLOEN(1),ILEN,ZXMP,ZMSK,ZSLA,ZSLO,ZCLO)
 
!  Interpolate with land-sea mask (4 points)
 
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &             NLOEN(1),ILEN,ZCMP(1,2),ZCMS,ZFLD,ZSLA,ZSLO,ZCLO,
     &             ZMSK,ZXMP,ZLSR(IPPO+1),ZXMS,SMASK)
 
      DO J=1,ILENE
        IF (ZLS(IPPO+J).LE.SMASK) THEN
          ZCMP(J,2)= ZTS(IPPO+J)
        ELSE
          IF (ZCMP(J,2).LE.SMANQ) ZCMP(J,2)= ZCMS(J)
        ENDIF
      ENDDO
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,2),SMASK)
 
!  Move to model height
 
      DO J=1,ILENI
        ZCMP(J,2)=ZCMP(J,2)+ZGST*ZGO(J)
      ENDDO
 
!     3.4 Mean Soil Temperature
 
 340  IF (.NOT.LLTP) GO TO 350
 
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      ALLOCATE ( ZMSK(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=15,FILE='tpl_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(15)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(15,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(15)
 
!  Define mask then reduce to sea level before interpolation
 
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ).LE.SMANQ) THEN
            ZMSK(J,JJ)= 1.
          ELSE
            ZMSK(J,JJ)= 0.
          ENDIF
          ZFLD(J,JJ)= ZFLD(J,JJ) - ZGST*ZREL(J,JJ)
        ENDDO
      ENDDO
 
!  Interpolate mask
 
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &            NLOEN(1),ILEN,ZXMP,ZMSK,ZSLA,ZSLO,ZCLO)
 
!  Interpolate with land-sea mask (4 points)
 
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &             NLOEN(1),ILEN,ZCMP(1,3),ZCMS,ZFLD,ZSLA,ZSLO,ZCLO,
     &             ZMSK,ZXMP,ZLSR(IPPO+1),ZXMS,SMASK)
 
      DO J=1,ILENE
        IF (ZLS(IPPO+J).LE.SMASK) THEN
          ZCMP(J,3)= ZTP(IPPO+J)
        ELSE
          IF (ZCMP(J,3).LE.SMANQ) ZCMP(J,3)= ZCMS(J)
        ENDIF
      ENDDO
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,3),SMASK)
 
!  Move to model height
 
      DO J=1,ILENI
        ZCMP(J,3)=ZCMP(J,3)+ZGST*ZGO(J)
      ENDDO
 
!     3.5 Surface moisture
 
 350  IF (LLRE) DEALLOCATE ( ZREL )
      IF (.NOT.LLWS) GO TO 360
 
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      ALLOCATE ( ZMSK(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=16,FILE='wsl_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(16)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(16,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(16)
 
!  Define mask
 
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ).LE.SMANQ) THEN
            ZMSK(J,JJ)= 1.
          ELSE
            ZMSK(J,JJ)= 0.
          ENDIF
        ENDDO
      ENDDO
 
!  Interpolate mask
 
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &            NLOEN(1),ILEN,ZXMP,ZMSK,ZSLA,ZSLO,ZCLO)
 
!  Interpolate with land-sea mask (4 points)
 
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &             NLOEN(1),ILEN,ZCMP(1,4),ZCMS,ZFLD,ZSLA,ZSLO,ZCLO,
     &             ZMSK,ZXMP,ZLSR(IPPO+1),ZXMS,SMASK)
 
      DO J=1,ILENE
        IF (ZLS(IPPO+J).LE.SMASK) THEN
          ZCMP(J,4)= 1.
        ELSE
          IF (ZCMP(J,4).LE.SMANQ) ZCMP(J,4)= ZCMS(J)
        ENDIF
      ENDDO
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,4),SMASK)
 
!     3.6 Soil moisture
 
 360  IF (.NOT.LLWP) GO TO 370
 
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      ALLOCATE ( ZMSK(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=17,FILE='wpl_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(17)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(17,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(17)
 
!  Define mask
 
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ).LE.SMANQ) THEN
            ZMSK(J,JJ)= 1.
          ELSE
            ZMSK(J,JJ)= 0.
          ENDIF
        ENDDO
      ENDDO
 
!  Interpolate mask
 
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &            NLOEN(1),ILEN,ZXMP,ZMSK,ZSLA,ZSLO,ZCLO)
 
!  Interpolate with land-sea mask (4 points)
 
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &             NLOEN(1),ILEN,ZCMP(1,5),ZCMS,ZFLD,ZSLA,ZSLO,ZCLO,
     &             ZMSK,ZXMP,ZLSR(IPPO+1),ZXMS,SMASK)
 
      DO J=1,ILENE
        IF (ZLS(IPPO+J).LE.SMASK) THEN
          ZCMP(J,5)= 1.
        ELSE
          IF (ZCMP(J,5).LE.SMANQ) ZCMP(J,5)= ZCMS(J)
        ENDIF
      ENDDO
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,5),SMASK)
 
!     3.7 Snow cover
 
 370  IF (.NOT.LLSN) GO TO 400
 
      ALLOCATE ( ZFLD(IDATX,IDATY) )
      ALLOCATE ( ZMSK(IDATX,IDATY) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
      ENDIF
 
!  Read
 
      OPEN(UNIT=18,FILE='snl_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(18)ZAUX1
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(JJ-1-JPBY)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(18,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(18)
 
!  Define mask
 
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ).LE.SMANQ) THEN
            ZMSK(J,JJ)= 1.
          ELSE
            ZMSK(J,JJ)= 0.
          ENDIF
        ENDDO
      ENDDO
 
!  Interpolate mask
 
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &            NLOEN(1),ILEN,ZXMP,ZMSK,ZSLA,ZSLO,ZCLO)
 
!  Interpolate with land-sea mask (4 points)
 
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,1,NPINT,ILENE,ICO,INJQ,INIQ,
     &             NLOEN(1),ILEN,ZCMP(1,6),ZCMS,ZFLD,ZSLA,ZSLO,ZCLO,
     &             ZMSK,ZXMP,ZLSR(IPPO+1),ZXMS,SMASK)
 
      DO J=1,ILENE
        IF (ZLS(IPPO+J).LE.SMASK) THEN
          ZCMP(J,6)= 0.
        ELSE
          IF (ZCMP(J,6).LE.SMANQ) ZCMP(J,6)= ZCMS(J)
        ENDIF
      ENDDO
 
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF
 
!  Add pole points
 
      ILENI=ILENE
      CALL POLADD(1,1,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP(1,6),SMASK)
 
!     ------------------------------------------------------------------
 
!     4. MODIFY INITIAL FIELDS.
!        ----------------------
 
 400  continue
 
!     4.1 Modifications on sea
 
      IF (LLST) THEN
        DO J=1,ILENI
          IF (ZLS(J).LE.SMASK) THEN
            ZTS(J)=MAX(0.,ZCMP(J,1))
            ZTP(J)=MAX(0.,ZCMP(J,1))
            IF (ZCMP(J,1).LE.TMERGL) THEN
              ZAL(J)= SALBB
              ZEM(J)= SEMIB
            ELSE
              ZAL(J)= SALBM
              ZEM(J)= SEMIM
            ENDIF
          ENDIF
        ENDDO
      ENDIF
 
!     4.2 Modifications on land
 
      IF (LLTS.OR.LLTP.OR.LLWS.OR.LLWP.OR.LLSN) THEN
        DO J=1,ILENI
          IF (ZLS(J).GT.SMASK) THEN
!  Read new fields
            IF (LLTS) ZTS(J)=MAX(0.,ZCMP(J,2))
            IF (LLTP) ZTP(J)=MAX(0.,ZCMP(J,3))
            IF (LLWS) ZWS(J)=MIN(1.,MAX(0.,ZCMP(J,4)))
            IF (LLWP) ZWP(J)=MIN(1.,MAX(0.,ZCMP(J,5)))
            IF (LLSN) ZSN(J)=MAX(0.,ZCMP(J,6))
!  No superficial fields available
            IF (LLTP.AND..NOT.LLTS) ZTS(J)=ZTP(J)
            IF (LLWP.AND..NOT.LLWS) ZWS(J)=ZWP(J)
!  Control of snow against temperature and moisture
            IF (LLSN) THEN
              IF ((ZSN(J).GT.ZEPS).AND..NOT.LLTS) ZTS(J)=MIN(ZTS(J),ZTR)
              IF ((ZSN(J).GT.ZEPS).AND..NOT.LLTP) ZTP(J)=MIN(ZTP(J),ZTR)
            ELSE
              IF ((ZTS(J).GT.ZTR).AND.LLTS) ZSN(J)=0.
              IF ((ZTP(J).GT.ZTR).AND.LLTP) ZSN(J)=0.
              IF ((ZWP(J).LT.SWR).AND.LLWP) ZSN(J)=0.
            ENDIF
!  Control for ice cap
            IF (NINT(ZIV(J)).EQ.NTPGLA) THEN
              ZWS(J)= 1.
              ZWP(J)= 1.
              ZSN(J)= ZNEI5
            ELSE
              ZSN(J)= MIN(ZSN(J),ZNEI4)
            ENDIF
          ENDIF
        ENDDO
      ENDIF
 
!     ------------------------------------------------------------------
 
!     5. WRITE.
!        ------
 
!     5.1 Albedo and emissivity (if modified according to SST)
 
      INIV=0 
      IF (LLST.AND.LSOLV) THEN
        CALL FAIENC(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZAL,LLCOSP)
        CALL FAIENC(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEM,LLCOSP)
      ENDIF
 
!     5.2 Climatological surface fields
 
      INIV=1
      CALL FAIENC(IREP,INUM,'SURF',INIV,'TEMPERATURE ',ZTS,LLCOSP)
      CALL FAIENC(IREP,INUM,'PROF',INIV,'TEMPERATURE ',ZTP,LLCOSP)
      CALL FAIENC(IREP,INUM,'SURF',INIV,'PROP.RMAX.EA',ZWS,LLCOSP)
      CALL FAIENC(IREP,INUM,'PROF',INIV,'PROP.RMAX.EA',ZWP,LLCOSP)
      CALL FAIENC(IREP,INUM,'SURF',INIV,'RESERV.NEIGE',ZSN,LLCOSP)
      IF (LLTP)
     &  CALL FAIENC(IREP,INUM,'RELA',INIV,'TEMPERATURE ',ZTP,LLCOSP)
      IF (LLWP)
     &  CALL FAIENC(IREP,INUM,'RELA',INIV,'PROP.RMAX.EA',ZWP,LLCOSP)
 
!     5.3 Control and close ARPEGE file
 
      CALL CHK923(INUM)
 
      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')
 
!     ------------------------------------------------------------------
 
      RETURN
      END
