      SUBROUTINE EINCLI6


      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
     &                     ,NDGL     ,NDLON  
      USE YOMDPHY  , ONLY : NCSS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHY1  , ONLY : TMERGL
      USE YOMCST   , ONLY : RG       ,RTT
      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPGLA   ,SMASK    ,SMANQ    ,STR      ,SWR      ,
     &            SALBM    ,SALBB    ,SEMIM    ,SEMIB    

#ifdef DOC
!**** *EINCLI6*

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

!     CALL EINCLI6

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!     EGEO923
!     EINTER6
!     EINTER8
!     EINTER10
!     ELECI
!     EBIEN
!     FA-LFI package (FAITOU,LFILAF,FAIRME)
!     CCHIEN
!     ECHK923

!     AUTHORS.
!     --------

!          D. GIARD      SEPTEMBER 1997, from INCLI6

!     MODIFICATIONS.
!     --------------
!     D. Giard 97-11-07 : call to EGEO923
!                         interpolation of SST with land-sea mask modified
!              97-12-08 : relaxation fields equal to deep ones
!                         NCSS=1 for ISBA
!              97-12-12 : call to ECHK923
!     E. BAZILE : 98-03-03 : Fraction of sea in the final grid 
!                            in EINTER10 and some corrections.
!     P. Le Moigne 98-04-02 : Modify intersection between mask and domain.
!     P. Le Moigne 98-05-14 : new way of reading binary data.
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to 
!                     the new EBICLI subroutine for biperiodicisation & writing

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
!  Interpolated data (C+I)
      REAL ZCMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),6)
     &    ,ZXMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZCMS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
!  Work array
      REAL ZXMS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
      REAL ZLSR((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
!  ALADIN fields
      REAL ZLS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZGO((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZIV((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZAL((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZEM((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZTS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZTP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZWS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZWP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZSN((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
!  Writing array (C+I+E)
      REAL ZEXT(NDLON*NDGL,0:9)
      REAL ZZEXT(NDLON*NDGL)
  
      CHARACTER CLNOMC*16,CLNOMF*16,CLFORM*12
      CHARACTER CLPREF(0:9)*8,CLSUFF(0:9)*12
      LOGICAL LLBIP(0:9),LLWRI(0:9)
      INTEGER INIVL(0:9)

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Constants

      ZEPS=1.E-6
      ZEPS1=0.1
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
      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1
      ITFING=IXFING*IYFING
      IDATY=NDATY+2*JPBY
      IDATX=NDATX+2*JPBX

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

      IF (LIEEE) THEN
        CLFORM='UNFORMATTED'
      ELSE
        CLFORM='FORMATTED'
      ENDIF

!     1.4 Geometry : initialize YEMCLI and YOMDIL

      CALL EGEO923

!     1.5 Arrays for final biperiodization and writing

      DO J=1,9
        LLBIP(J)=.TRUE.
        LLWRI(J)=.TRUE.
        INIVL(J)= 1
      ENDDO
      LLBIP(0)=.FALSE.
      LLWRI(0)=.FALSE.
      INIVL(0)= 0

      DO JC=0,9
        DO J=1,NDGL*NDLON
          ZEXT(J,JC)= 0.
        ENDDO
      ENDDO

      DO J=1,NDGL*NDLON
          ZZEXT(J)= 0.
      ENDDO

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
        IF (.NOT.LLTM) CALL ABOR1(' EINCLI6 : LAND-SEA MASK MISSING !')
      ELSE
        LLTM=.FALSE.
      ENDIF
      IF (LLTS.OR.LLTP) THEN
        IF (.NOT.LLRE) CALL ABOR1(' EINCLI6 : OROGRAPHY MISSING !')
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
     &  CALL ABOR1(' EINCLI6 : NEW SURFACE FIELDS MISSING !')

      WRITE(NULOUT,'('' NEW FIELDS TO BE USED BY EINCLI6 :'')')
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
      CALL CCHIEN(CLNOMC,INUM,IINF)

!     2.4 Read ARPEGE fields - surface constants

      INIV=0
!  Land-sea mask
      CALL ELECI(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZLS,NULOUT)
      DO J=1,ITFING
        ZLSR(J)=1.-ZLS(J)
      ENDDO
!  Land-sea mask on C+I+E zone
      CALL FACILE(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZZEXT(1),.FALSE.)
      ZEXT(:,0)=ZZEXT(:)
!  Orography*g (if required for temperature)
      IF (LLRE.OR.LLST) THEN
        CALL ELECI(IREP,INUM,'SURF',INIV,'GEOPOTENTIEL',ZGO,NULOUT)
      ENDIF
!  Land-use type (to control snow cover or soil moisture)
      IF (LLWS.OR.LLWP.OR.LLSN) THEN
        CALL ELECI(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZIV,NULOUT)
      ENDIF
!  Albedo and emissivity (to be modified according to SST)
      IF (LLST.AND.LSOLV) THEN
        CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZAL,NULOUT)
        CALL ELECI(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEM,NULOUT)
      ENDIF

!     2.5 Read ARPEGE fields - climatology

      INIV=1
      CALL ELECI(IREP,INUM,'SURF',INIV,'TEMPERATURE ',ZTS,NULOUT)
      CALL ELECI(IREP,INUM,'PROF',INIV,'TEMPERATURE ',ZTP,NULOUT)
      CALL ELECI(IREP,INUM,'SURF',INIV,'PROP.RMAX.EA',ZWS,NULOUT)
      CALL ELECI(IREP,INUM,'PROF',INIV,'PROP.RMAX.EA',ZWP,NULOUT)
      CALL ELECI(IREP,INUM,'SURF',INIV,'RESERV.NEIGE',ZSN,NULOUT)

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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZITM(J,JJ)=ZAUX1(IZ)
            ZFLD(J,JJ)=ZAUX2(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(11,*)
     &      ((ZITM(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
        READ(13,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(11)
      CLOSE(13)

!  Interpolate temperature with land-sea mask (12/4 points)

      CALL EINTER6(ZFLD,IDATY,IDATX,1,ZCMP(1,1),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &             ZITM,ZLS(1),SMASK)

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZITM )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
        DEALLOCATE (ZAUX2)
      ENDIF

!  Move to model height

      DO J=1,ITFING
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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZREL(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(12,*)
     &      ((ZREL(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(14,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(14)
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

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

      CALL EINTER8(ZMSK,IDATY,IDATX,1,ZXMP,
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Intersection between mask and domain

      IMSKR=0
      IMSKI=0
      DO J=1,ITFING
        IF (ZXMP(J).GT.0.) IMSKR=IMSKR+1
        IF (ZXMP(J).GT.1.-ZEPS1) IMSKI=IMSKI+1
      ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask

      IF (IMSKR.EQ.0) THEN
        WRITE(NULOUT,'('' NO EFFECTIVE MASK FOR Ts'')')
        CALL EINTER8(ZFLD,IDATY,IDATX,1,ZCMP(1,2),
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain

      ELSEIF (IMSKI.EQ.ITFING) THEN
        CALL ABOR1(' EINCLI6 - Ts : NO AVAILABLE DATA FOR THIS AREA !')

!  Standard case : interpolation of data with a mask (4 points)

      ELSE
        CALL EINTER10(ZFLD,IDATY,IDATX,1,ZCMP(1,2),ZCMS,
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &               ZMSK,ZXMP,ZLSR,ZXMS,SMASK)

        DO J=1,ITFING
          IF (ZLS(J).GT.SMASK) THEN
            IF (ZCMP(J,2).LE.SMANQ) ZCMP(J,2)= ZCMS(J)
          ENDIF
        ENDDO

      ENDIF

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )

!  Move to model height

      DO J=1,ITFING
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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(15,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(15)
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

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

      CALL EINTER8(ZMSK,IDATY,IDATX,1,ZXMP,
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Intersection between mask and domain

      IMSKR=0
      IMSKI=0
      DO J=1,ITFING
        IF (ZXMP(J).GT.0.) IMSKR=IMSKR+1
        IF (ZXMP(J).GT.1.-ZEPS1) IMSKI=IMSKI+1
      ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask

      IF (IMSKR.EQ.0) THEN
        WRITE(NULOUT,'('' NO EFFECTIVE MASK FOR Tp'')')
        CALL EINTER8(ZFLD,IDATY,IDATX,1,ZCMP(1,3),
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain

      ELSEIF (IMSKI.EQ.ITFING) THEN
        CALL ABOR1(' EINCLI6 - Tp : NO AVAILABLE DATA FOR THIS AREA !')

!  Standard case : interpolation of data with a mask (4 points)

      ELSE
        CALL EINTER10(ZFLD,IDATY,IDATX,1,ZCMP(1,3),ZCMS,
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &               ZMSK,ZXMP,ZLSR,ZXMS,SMASK)

        DO J=1,ITFING
          IF (ZLS(J).GT.SMASK) THEN
            IF (ZCMP(J,3).LE.SMANQ) ZCMP(J,3)= ZCMS(J)
          ENDIF
        ENDDO

      ENDIF

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )

!  Move to model height

      DO J=1,ITFING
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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(16,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(16)
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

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

      CALL EINTER8(ZMSK,IDATY,IDATX,1,ZXMP,
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Intersection between mask and domain

      IMSKR=0
      IMSKI=0
      DO J=1,ITFING
        IF (ZXMP(J).GT.0.) IMSKR=IMSKR+1
        IF (ZXMP(J).GT.1.-ZEPS1) IMSKI=IMSKI+1
      ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask

      IF (IMSKR.EQ.0) THEN
        WRITE(NULOUT,'('' NO EFFECTIVE MASK FOR ws'')')
        CALL EINTER8(ZFLD,IDATY,IDATX,1,ZCMP(1,4),
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain

      ELSEIF (IMSKI.EQ.ITFING) THEN
        CALL ABOR1(' EINCLI6 - ws : NO AVAILABLE DATA FOR THIS AREA !')

!  Standard case : interpolation of data with a mask (4 points)

      ELSE
        CALL EINTER10(ZFLD,IDATY,IDATX,1,ZCMP(1,4),ZCMS,
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &               ZMSK,ZXMP,ZLSR,ZXMS,SMASK)

        DO J=1,ITFING
          IF (ZLS(J).GT.SMASK) THEN
            IF (ZCMP(J,4).LE.SMANQ) ZCMP(J,4)= ZCMS(J)
          ENDIF
        ENDDO

      ENDIF

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )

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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(17,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(17)
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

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

      CALL EINTER8(ZMSK,IDATY,IDATX,1,ZXMP,
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Intersection between mask and domain

      IMSKR=0
      IMSKI=0
      DO J=1,ITFING
        IF (ZXMP(J).GT.0.) IMSKR=IMSKR+1
        IF (ZXMP(J).GT.1.-ZEPS1) IMSKI=IMSKI+1
      ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask

      IF (IMSKR.EQ.0) THEN
        WRITE(NULOUT,'('' NO EFFECTIVE MASK FOR wp'')')
        CALL EINTER8(ZFLD,IDATY,IDATX,1,ZCMP(1,5),
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain

      ELSEIF (IMSKI.EQ.ITFING) THEN
        CALL ABOR1(' EINCLI6 - wp : NO AVAILABLE DATA FOR THIS AREA !')

!  Standard case : interpolation of data with a mask (4 points)

      ELSE
        CALL EINTER10(ZFLD,IDATY,IDATX,1,ZCMP(1,5),ZCMS,
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &               ZMSK,ZXMP,ZLSR,ZXMS,SMASK)

        DO J=1,ITFING
          IF (ZLS(J).GT.SMASK) THEN
            IF (ZCMP(J,5).LE.SMANQ) ZCMP(J,5)= ZCMS(J)
          ENDIF
        ENDDO

      ENDIF

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )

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
        DO JJ=NDATY+JPBY,1+JPBY,-1
          DO J=1+JPBX,NDATX+JPBX
            IZ=J-JPBX+(NDATY+JPBY-JJ)*NDATX
            ZFLD(J,JJ)=ZAUX1(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(18,*)
     &      ((ZFLD(J,JJ),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
      ENDIF
      CLOSE(18)
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
      ENDIF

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

      CALL EINTER8(ZMSK,IDATY,IDATX,1,ZXMP,
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Intersection between mask and domain

      IMSKR=0
      IMSKI=0
      DO J=1,ITFING
        IF (ZXMP(J).GT.0.) IMSKR=IMSKR+1
        IF (ZXMP(J).GT.1.-ZEPS1) IMSKI=IMSKI+1
      ENDDO

!  No mask over the ALADIN domain : interpolation of data without mask

      IF (IMSKR.EQ.0) THEN
        WRITE(NULOUT,'('' NO EFFECTIVE MASK FOR Sn'')')
        CALL EINTER8(ZFLD,IDATY,IDATX,1,ZCMP(1,6),
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  No available data over the ALADIN domain

      ELSEIF (IMSKI.EQ.ITFING) THEN
        CALL ABOR1(' EINCLI6 - Sn : NO AVAILABLE DATA FOR THIS AREA !')

!  Standard case : interpolation of data with a mask (4 points)

      ELSE
        CALL EINTER10(ZFLD,IDATY,IDATX,1,ZCMP(1,6),ZCMS,
     &               IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &               ZMSK,ZXMP,ZLSR,ZXMS,SMASK)

        DO J=1,ITFING
          IF (ZLS(J).GT.SMASK) THEN
            IF (ZCMP(J,6).LE.SMANQ) ZCMP(J,6)= ZCMS(J)
          ENDIF
        ENDDO

      ENDIF

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZMSK )

!     ------------------------------------------------------------------

!     4. MODIFY INITIAL FIELDS.
!        ----------------------

 400  CONTINUE

!     4.1 Modifications on sea

      IF (LLST) THEN
        DO J=1,ITFING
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
        DO J=1,ITFING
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

!     5.1 Setup

! Land-sea mask
      CLPREF(0)= 'SURF'
      CLSUFF(0)= 'IND.TERREMER'
! Climatological surface fields
      CLPREF(1)= 'SURF'
      CLPREF(2)= 'PROF'
      CLPREF(3)= 'SURF'
      CLPREF(4)= 'PROF'
      CLPREF(5)= 'SURF'
      CLSUFF(1)= 'TEMPERATURE '
      CLSUFF(2)= 'TEMPERATURE '
      CLSUFF(3)= 'PROP.RMAX.EA'
      CLSUFF(4)= 'PROP.RMAX.EA'
      CLSUFF(5)= 'RESERV.NEIGE'
      DO J=1,ITFING
        ZEXT(J,1)= ZTS(J)
        ZEXT(J,2)= ZTP(J)
        ZEXT(J,3)= ZWS(J)
        ZEXT(J,4)= ZWP(J)
        ZEXT(J,5)= ZSN(J)
      ENDDO
      IFLD=5
      I=IFLD
! Relaxation fields
      IF (LLTP) THEN
        I=I+1
        CLPREF(I)= 'RELA'
        CLSUFF(I)= 'TEMPERATURE '
        DO J=1,ITFING
          ZEXT(J,I)= ZTP(J)
        ENDDO
      ENDIF
      IF (LLWP) THEN
        I=I+1
        CLPREF(I)= 'RELA'
        CLSUFF(I)= 'PROP.RMAX.EA'
        DO J=1,ITFING
          ZEXT(J,I)= ZWP(J)
        ENDDO
      ENDIF
      IFLD=I
! Albedo and emissivity
      IF (LLST.AND.LSOLV) THEN
        CLPREF(I+1)= 'SURF'
        CLPREF(I+2)= 'SURF'
        CLSUFF(I+1)= 'ALBEDO      '
        CLSUFF(I+2)= 'EMISSIVITE  '
        INIVL(I+1)= 0
        INIVL(I+2)= 0
        DO J=1,ITFING
          ZEXT(J,I+1)= ZAL(J)
          ZEXT(J,I+2)= ZEM(J)
        ENDDO
        IFLD=IFLD+2
      ENDIF

!     5.2 Biperiodization and writing

      CALL EBICLI(IFLD+1,INIVL(0),CLPREF(0),CLSUFF(0),INUM,ZEXT(1,0),
     &            LLBIP(0),LLWRI(0))

!*!     5.1 Albedo and emissivity (if modified according to SST)
!*
!*      INIV=0 
!*      IF (LLST.AND.LSOLV) THEN
!*        CALL EBIEN(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZAL,NULOUT)
!*        CALL EBIEN(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEM,NULOUT)
!*      ENDIF
!*
!*!     5.2 Climatological surface fields
!*
!*      INIV=1
!*      CALL EBIEN(IREP,INUM,'SURF',INIV,'TEMPERATURE ',ZTS,NULOUT)
!*      CALL EBIEN(IREP,INUM,'PROF',INIV,'TEMPERATURE ',ZTP,NULOUT)
!*      CALL EBIEN(IREP,INUM,'SURF',INIV,'PROP.RMAX.EA',ZWS,NULOUT)
!*      CALL EBIEN(IREP,INUM,'PROF',INIV,'PROP.RMAX.EA',ZWP,NULOUT)
!*      CALL EBIEN(IREP,INUM,'SURF',INIV,'RESERV.NEIGE',ZSN,NULOUT)
!*      IF (LLTP)
!*     &  CALL EBIEN(IREP,INUM,'RELA',INIV,'TEMPERATURE ',ZTP,NULOUT)
!*      IF (LLWP)
!*     &  CALL EBIEN(IREP,INUM,'RELA',INIV,'PROP.RMAX.EA',ZWP,NULOUT)
!*
!*!
!     5.3 Control and close ARPEGE file

      CALL ECHK923(INUM)

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EINCLI6
