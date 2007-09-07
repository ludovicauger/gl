       PROGRAM INTSST
C
C       ORIGINAL  *P. VITERBO*     ECMWF    7-4-94
C                  N. Wedi         ECMWF    1996 update Fujitsu
C                  P. Viterbo      ECMWF    30-10-1997 add monthly albedo
C                  P. Viterbo      ECMWF    28-08-1998 add albedo handling
C                                                      for seasonal forecasts
C                  P. Viterbo      ECMWF     5-07-1999 add sea-ice fraction
C                  P. Viterbo      ECMWF     22-03-2000 add options -A and -O
C
C    THIS PROGRAM INTERPOLATES SOIL TEMPERATURES FROM ONE RESOLUTION
C    TO ANOTHER, If needed, it also puts the albedo in the interpolated
C    file. If needed it also creates information on the sea-ice fraction
C    either by interpolating the input field or by creating that from
C    SST. Alternatively, in the case of a seasonal forecast, it creates
C    a consecutive set of monthly albedos that spans the integration
C    period. Yet another mode (-A) is to intersperse the time-interpolated
C    monthly albedo with the SST information (no spatial interpolation),
C    an option for pre-prepared SSTs at the right resolution, such as
C    AMIP. Lastlym if there is only one event of z/lsm in the input file
C    call the absolute with -O. INPUTS AND OUTPUTS ARE GRIB CODED.
C
      PARAMETER( JBYTLEN=4 )
      PARAMETER(JLENF=1000000,  JLENG=1000000, JMON=12,
     *    JLENV=100,KPLAT=1024,KD2=22+KPLAT,ILV=10+JLENV)
C
      INTEGER GETOPT,GETOARG
      CHARACTER*80 CLARG
      CHARACTER CLOPT
      CHARACTER*128 YINPF1, YINPF2, YINPF3, YINPF4, YOUTF,YINICE
      INTEGER ISEC0(2),ISEC1(1024),ISEC2(KD2),ISEC3(2),ISEC4(1024)
      INTEGER ISSEC0(2),ISSEC1(1024),ISSEC2(KD2),ISSEC3(2),ISSEC4(1024)
      integer insec1(1024)
      INTEGER IGRIB(JLENG)
      REAL ZSEC2(ILV),ZSEC3(2)
      REAL ZSSEC2(ILV),ZSSEC3(2)
C
      INTEGER ILNO(KPLAT),ILNI(KPLAT)
      REAL ZLTO(KPLAT),ZLTI(KPLAT)
      REAL X(JLENF),SLMI(JLENF),SLMO(JLENF),ZI(JLENF),ZO(JLENF),
     S     STI(JLENF),STO(JLENF),CI(JLENF),CO(JLENF),ZIZERO(JLENF),
     S     ZOZERO(JLENF),XCO(JLENF)
      real,allocatable :: clim(:,:),expt(:),zsec4(:)
      LOGICAL LLMAL,LLFIRST,llseas,llamipsst,llonezsst,llreadzsst

      data LLFIRST/.TRUE./

C     ------------------------------------------------------------------
C
C - Time functions
C   the descriptions are in the annex 1 of the documentation
C
C TIME
C
C NDD   : extraxt dd from ccaammdd
C NMM   : extract mm from ccaammdd
C NAA   : extract aa from ccaammdd
C NCCAA : extract ccaa from ccaammdd
C NAMD  : extract aammdd from ccaammdd
C NCTH  : turn seconds into hours
C RTIME : returns the time of the model (in seconds of course!)
C
      NDD(KGRDAT)  =MOD(KGRDAT,100)
      NMM(KGRDAT)  =MOD((KGRDAT-NDD(KGRDAT))/100,100)
      NCCAA(KGRDAT)=KGRDAT/10000
      NAA(KGRDAT)=MOD(NCCAA(KGRDAT),100)
      NAMD(KGRDAT)=MOD(KGRDAT,1000000)
      NCTH(KSEC)=KSEC/3600
C
      NZZAA(KAAAA,KMM)=KAAAA-( (1-ISIGN(1,KMM-3))/2 )
      NZZMM(KMM)=KMM+6*(1-ISIGN(1,KMM-3))
      RJUDAT(KAAAA,KMM,KDD)=1720994.5 + FLOAT(
     S   2-NZZAA(KAAAA,KMM)/100 + (NZZAA(KAAAA,KMM)/100)/4
     S + INT(365.25*FLOAT(NZZAA(KAAAA,KMM)))
     S + INT(30.601*FLOAT(NZZMM(KMM)+1))
     S + KDD)
      RTIME(KAAAA,KMM,KDD,KSS)=(RJUDAT(KAAAA,KMM,KDD)-2451545.)
     S     *RDAY+FLOAT(KSS)
C    -------------------------------------------------------------
c=======================================================================

      data RDAY/86400./
C
      ZPI=2.*ASIN(1.)
C
C     1. READS AND DECODES FINAL OROGRAPHY AND LSM
C
C     1.1 READS DATA
C
      LLMAL=.FALSE.
      IARG=0
      llseas=.false.
      llamipsst=.false.
      llonezsst=.false.
      llreadzsst=.true.
      YINICE="none"
      GET_LOOP:DO
        IOPTVAL=GETOPT('s:g:z:o:a:D:S:i:AO?',CLARG)
        CLOPT=CHAR(IOPTVAL)
        IF (IOPTVAL == -1) THEN
          IF(IARG == 0) THEN
            print *,'NO OPTION SUPPLIED ...'
            print *,'USAGE: intsst -s input_sst -z input_zlsm ',
     S              '-g input_sfc -o output -a mon_alb [-i use] [-O]'
            print *,'or'
            print *,'USAGE: intsst -s input_sst -z input_zlsm ',
     S              '-g input_sfc -o output -a mon_alb [-i create] [-O]'
            print *,'or'
            print *,'USAGE: intsst -s input_sst -A ',
     S              '-g input_sfc -o output -a mon_alb [-i use]'
            print *,'or'
            print *,'USAGE: intsst -s input_sst -A ',
     S              '-g input_sfc -o output -a mon_alb [-i create]'
            print *,'or'
            print *,
     S       'USAGE: intsst -D date -S step -o output -a mon_alb'
            print *,'more help with "intsst -\?"'
            stop
          ELSE 
            EXIT GET_LOOP
          ENDIF
        ENDIF
        IF(CLOPT == 's') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A128)') YINPF1
        ENDIF
        IF(CLOPT == 'g') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A128)') YINPF2
        ENDIF
        IF(CLOPT == 'z') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A128)') YINPF3
        ENDIF
        IF(CLOPT == 'o') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A128)') YOUTF
        ENDIF
        IF(CLOPT == 'a') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A128)') YINPF4
          LLMAL=.TRUE.
          icodemo=174
        ENDIF
        IF(CLOPT == 'D') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(i8.8)') idate
          LLSEAS=.true.
        ENDIF
        IF(CLOPT == 'S') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(i10)') istep
        ENDIF
        IF(CLOPT == 'i') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(a)') YINICE
          IF (YINICE /= 'none' .and. YINICE /= 'use' 
     &                         .and. YINICE /= 'create') THEN
            print *,'option -i ',YINICE(1:len_trim(YINICE)),'   used'
            print *,'option -i use or -i create ONLY'
            STOP
          ENDIF
        ENDIF
        IF(CLOPT == 'A') THEN
          IARG=IARG+1
          llamipsst=.true.
        ENDIF
        IF(CLOPT == 'O') THEN
          IARG=IARG+1
          llonezsst=.true.
        ENDIF
        IF(CLOPT == '?') THEN
          print *,
     S     'intsst prepares data for long runs, i.e.'
          print *,
     S     'interpolates sst data and gets the monthly climate fields '
          print *,
     S     'input_sst  == STL1 data for the forecast period'
          print *,
     S     'input_zlsm == Z/LSM data for the forecast period'
          print *,
     S     '  OR          Z/LSM data for one event, if option -O'
          print *,
     S     'input_sfc  == surface fields initial data file'
          print *,
     S     'output     == output sst data for SST and monthly climates',
     S     'in the IFS'
          print *,
     S     'mon_alb    == monthly albedo at the output resolution'
          print *,
     S     'ice_usage  == use       if present in input data'
          print *,
     S     '           == create    if built from SST data'
          print *,'USAGE: intsst -s input_sst -z input_zlsm ',
     S              '-g input_sfc -o output -a mon_alb -i ice_usage'
          print *,' OR, in the case of seasonal forecasts'
          print *,
     S     'intsst creates a set of monthly climates, only '
          print *,
     S     'date       == initial date of the forecast, YYYYMMDD '
          print *,
     S     'step       == length of the forecast, in hours '
          print *,
     S     'output     == output monthly climates in the IFS'
          print *,
     S     'mon_alb    == monthly albedo at the output resolution'
          print *,'USAGE: intsst -D date -S step ',
     S              '-o output -a mon_alb'
          print *,' OR, in the case of only one event in your z/lsm'
          print *,'   file'
          print *,
     S     'intsst intersperses the time-interpolated albedo with ',
     S     'the SST fields '
          print *,
     S     'input_sst  == STL1 data for the forecast period'
          print *,
     S     'input_sfc  == surface fields initial data file'
          print *,
     S     'output     == output sst data for SST and monthly climates',
     S     'in the IFS'
          print *,
     S     'mon_alb    == monthly albedo at the output resolution'
          print *,
     S     'ice_usage  == use       if present in input data'
          print *,
     S     '           == create    if built from SST data'
          print *,'USAGE: intsst -s input_sst -A ',
     S              '-g input_sfc -o output -a mon_alb -i ice_usage'
          stop
        ENDIF
      ENDDO GET_LOOP   

      if (.not.llseas) then
        if (.not. llamipsst) then
          CALL PBOPEN(INZLSM,YINPF3,'r',Iret)
          IF ( Iret /= 0 ) THEN
            PRINT *,'(ERROR PBOPEN zlsm gribfile) Iret= ',Iret
            CALL ABORT
          ENDIF
        endif

        CALL PBOPEN(INSST,YINPF1,'r',Iret)
        IF ( Iret /= 0 ) THEN
          PRINT *,'(ERROR PBOPEN sst gribfile) Iret= ',Iret
          CALL ABORT
        ENDIF

        CALL PBOPEN(INSFC,YINPF2,'r',Iret)
        IF ( Iret /= 0 ) THEN
          PRINT *,'(ERROR PBOPEN sfc gribfile) Iret= ',Iret
          CALL ABORT
        ENDIF
      endif

      IF (LLMAL) THEN
        CALL PBOPEN(INMAL,YINPF4,'r',Iret)
        IF ( Iret /= 0 ) THEN
          PRINT *,'(ERROR PBOPEN mon_alb gribfile) Iret= ',Iret
          CALL ABORT
        ENDIF
      ENDIF

      if (yinice == 'use') then
        iclan=2
      else
        iclan=1
      endif
 
      CALL PBOPEN(IOUT,YOUTF,'w',Iret)
      IF ( Iret /= 0 ) THEN
      	PRINT *,'(ERROR PBOPEN OUTPUT FILE) Iret= ',Iret
        CALL ABORT
      ENDIF

      if (.not.llseas) then
        JFI=0
        READ_LOOP_1:DO 
          JFI=JFI+1
          CALL PBGRIB(INSFC,IGRIB,JLENG*JBYTLEN,ILTRUE,Iret)
          IF ( Iret /= 0 ) THEN
            IF ( iret == -1 ) THEN
              EXIT READ_LOOP_1
            ELSE
       	      PRINT *,' Iret= ',Iret
              CALL ABORT
            ENDIF
          ENDIF  

          X(1:JLENF)=0.
C
          Iret=0

          CALL GRIBEX(ISSEC0,ISSEC1,ISSEC2,ZSSEC2,ISSEC3,ZSSEC3,ISSEC4,
     *  	    X    ,JLENF,IGRIB,JLENG,IWORD,'D',IRET)

          IF(IRET > 0) THEN
            WRITE(*,*) ' IRET= ',IRET
            STOP 'DECODE'
          ENDIF

          IPAR=ISSEC1(6)
          IGGO=ISSEC4(1)
C
C     1.2 STORES RESOLUTION INFORMATION
C
          IF (JFI == 1) THEN
            IGLO=ISSEC2(3)
            ZLATO=FLOAT(ISSEC2(4))/1000.
            ZLATI=-2.*ZLATO/FLOAT(IGLO-1)
            DO J=1,IGLO
              ZLTO(J)=ZLATO+FLOAT(J-1)*ZLATI
              IF (ISSEC2(17) == 1) THEN
                ILNO(J)=ISSEC2(22+J)
              ELSE
                ILNO(J)=ISSEC2(2)
              ENDIF
            ENDDO
          ENDIF
C
C     1.3 TRANSFORMS INTO 2D ARRAY
C
          IF (IPAR == 129) THEN
            CALL AR2D(X,IGGO,ILNO,IGLO,2*IGLO,ZO)
            ZOZERO(1:IGLO*2*IGLO)=0.
          ELSE IF (IPAR == 172) THEN
            CALL AR2D(X,IGGO,ILNO,IGLO,2*IGLO,SLMO)
          ENDIF
          IGRIB(1:JLENG)=0.
        ENDDO READ_LOOP_1 
      endif
 
c            1.4     Read first record of monthly albedo

      IF (LLMAL) THEN
        ilenb=JLENG * jbytlen
        call pbgrib(inmal,igrib,ilenb,ilenoutb,iret)
        if (iret  /=  0) then
          write(*,
     1    '(''Error reading monthly albedo file, iret = '',i10)')
     1             iret
          call abort
        endif

c            1.5     Unpack header records to determine data lengths

        call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1            zsec4,jlenf,igrib,JLENG,iword,'J',iret)
        if (iret  /=  0) then
          write(*,
     1     '(''Error decoding first monthly climate file record'')')
          write(*,'(''iret = '',i10)') iret
          call abort
        endif

c            1.6     Allocate arrays dynamically

        len=isec4(1)
        allocate(clim(len,JMON))
        allocate(expt(len))
        allocate(zsec4(len))

        ifoundfi=0
 
c            1.7     Loop over climate file, reading GRIB records

        scan:do
          if ( .not.LLFIRST ) then
            call pbgrib(inmal,igrib,ilenb,ilenoutb,iret)
            if (iret  /=  0) then
              if (iret  ==  -1) then
                if (ifoundfi  ==  JMON) exit scan
                write(*,
     1           '(''EOF detected on monthly albedo file'')')
                write(*,'(''Number of fields located = '',i10)')
     1           ifoundfi
                write(*,'(''Number of fields required = '',i10)')
     1           JMON
                call abort
              else
                write(*,'(''Error reading monthly albedo file'')')
                write(*,'(''iret = '',i10)') iret
                call abort
              endif
            endif
          endif
          LLFIRST=.FALSE.

c            1.8     Decode GRIB

          call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1     zsec4,len,igrib,JLENG,iword,'D',iret)
          if (iret  /=  0) then
            write(*,
     1       '(''Error decoding monthly climate GRIB record'')')
            write(*,'(''iret = '',i10)') iret
            call abort
          endif

c            1.9     Store monthly climate data values in array clim

          icode=isec1(6)

          if (icodemo == icode) then
            imo=isec1(11)
            clim(:,imo)=zsec4(:)
            ifoundfi=ifoundfi+1
          endif
        enddo scan
      endif

c  creates a consecutive set of monthly files, spanning the integration
c  period, in case of a seasonal run

      if (llseas) then

c find first year_month needed
        imm=nmm(idate)
        imb=mod(imm+10,12)+1
        iyb=nccaa(idate)
        if (imb == 12) iyb=iyb-1
        imm=imb
        iyy=iyb
c find julian date corresponding to last year_month needed
        zjdb=rjudat(nccaa(idate),nmm(idate),ndd(idate))
c add integration period plus two months for interpolation at the end
        zjde=zjdb+real(istep)/24.+62.
c scan through the months
        do
          zjd=rjudat(iyy,imm,1)
          if (zjd > zjde) exit

c            2.10     Encode GRIB

          icc=iyy/100
          iy=iyy-icc*100
          isec1(10)=iy
          isec1(11)=imm
          isec1(21)=icc+1

          call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1                  clim(1,imm),len,igrib,JLENG,iword,'C',iret)
          if (iret  /=  0) then
            write(*,
     1       '(''Error encoding monthly climate albedo'')')
            write(*,'(''iret = '',i10)') iret
            call abort
          endif

c            2.11    Write modified GRIB record to file _mon_out

          call pbwrite(iout,igrib,iword*jbytlen,iret)
          if (iret  ==  -1) then
            write(*,'(''Error writing GRIB record'')')
            write(*,'(''iret = '',i10)') iret
            write(*,'(''icode = '',i10)') icode
            call abort
          endif
          
c find next year_month
          imm=imm+1
          if (imm == 13) imm=1
          if (imm == 1) iyy=iyy+1
        enddo
        stop

      endif 

C
C     2. SCANS THROUGH THE INPUT FIELDS
C
      READ_LOOP_2: DO
C
C     2.1 READS ORO AND LSM OF THE INPUT GRID
C
        if (.not. llamipsst.and.llreadzsst) then
          DO JFI=1,2
            CALL PBGRIB(INZLSM,IGRIB,JLENG*JBYTLEN,ILTRUE,IRET)

            IF ( IRET /= 0 ) THEN
              IF ( IRET == -1 ) THEN
                EXIT READ_LOOP_2
              ELSE
      	       PRINT *,' IRET= ',IRET
                CALL ABORT
              ENDIF
            ENDIF

            X(1:jlenf)=0.
C
            IRET=0
            CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     *                  X    ,JLENF,IGRIB,JLENG,IWORD,'D',IRET)

            IF(IRET > 0) THEN
              WRITE(*,*) ' IRET= ',IRET
              STOP 'DECODE'
            ENDIF

            IPAR=ISEC1(6)
            IGGI=ISEC4(1)
C
C     2.2 STORES RESOLUTION INFORMATION
C
            IGLI=ISEC2(3)
            ZLATO=FLOAT(ISEC2(4))/1000.
            ZLATI=-2.*ZLATO/FLOAT(IGLI-1)
            DO JG=1,IGLI
              ZLTI(JG)=ZLATO+FLOAT(JG-1)*ZLATI
              IF (ISEC2(17) == 1) THEN
                ILNI(JG)=ISEC2(22+JG)
              ELSE
                ILNI(JG)=ISEC2(2)
              ENDIF
            ENDDO
C
C     2.3 TRANSFORMS ORO AND LSM INTO 2D ARRAY
C
            IF (IPAR == 129) THEN
              CALL AR2D(X,IGGI,ILNI,IGLI,2*IGLI,ZI)
              ZIZERO(1:IGLI*2*IGLI)=0.
            ELSE IF (IPAR == 172) THEN
              CALL AR2D(X,IGGI,ILNI,IGLI,2*IGLI,SLMI)
            ENDIF
          ENDDO
          if (llonezsst) llreadzsst=.false.
        endif
C
C     2.4 READS SST and possibly sea-ice DATA
C
        CLAN: do jcan=1,ICLAN
          CALL PBGRIB(INSST,IGRIB,JLENG*JBYTLEN,ILTRUE,IRET)
       
          IF ( IRET /= 0 ) THEN
            IF ( IRET == -1 ) THEN
              EXIT READ_LOOP_2
            ELSE
      	     PRINT *,' IRET= ',IRET
              CALL ABORT
            ENDIF
          ENDIF
C
          DO J=1,JLENF
            X(J)=0.
          ENDDO
C
          IRET=0
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     *              X    ,JLENF,IGRIB,JLENG,IWORD,'D',IRET)
          IF(IRET > 0) THEN
            WRITE(*,*) ' IRET= ',IRET
            STOP 'DECODE'
          ENDIF

          IGGI=ISEC4(1)

          if (llamipsst .and. iggi /= iggo) then
            PRINT *,' output and input resolutions are different'
            CALL ABORT
          endif

C
C     2.5 TRANSFORMS ST INTO 2D ARRAY
C
          IF (IGGI /= IGGO) THEN
            if (isec1(6) == 139) then
              CALL AR2D(X,IGGI,ILNI,IGLI,2*IGLI,STI)
C
C     2.6 INTERPOLATE ST
C
              CALL INTER(IGLI,2*IGLI,IGLO,2*IGLO,ILNO,ILNI,IGLO+1,
     &               2*IGLO+2,2*IGLI+1,ZLTO,STI,SLMI,SLMO,ZI,ZO,STO)
C  clip ocean values to realistic values, to avoid lsm incompatibilities
              RTT=273.16
              RTupper=RTT+40.
              ibeg=0
              do jg=1,iglo
                do jl=1,ilno(jg)
                  ijl=ibeg+jl
                  if (slmo(ijl) <= 0.5) then
                    sto(ijl)=min(rtupper,sto(ijl))
                  endif
                enddo
                ibeg=ibeg+2*iglo
              enddo

C
C     2.7 TRANSFORM ST INTO 1D ARRAY
C
              CALL AR1D(STO,IGLO,2*IGLO,ILNO,JLENF,X,IGGO)
            else if (isec1(6) == 31) then
              CALL AR2D(X,IGGI,ILNI,IGLI,2*IGLI,CI)
C
C     interpolate sea-ice
C
              CALL INTER(IGLI,2*IGLI,IGLO,2*IGLO,ILNO,ILNI,IGLO+1,
     &         2*IGLO+2,2*IGLI+1,ZLTO,CI,SLMI,SLMO,ZIZERO,ZOZERO,CO)
c
              CALL AR1D(CO,IGLO,2*IGLO,ILNO,JLENF,X,IGGO)
            endif
          else
            CALL AR2D(X,IGGO,ILNO,IGLO,2*IGLO,STO)
C  clip ocean values to realistic values, to avoid lsm incompatibilities
            if (isec1(6) == 139) then
              RTT=273.16
              RTupper=RTT+40.
              ibeg=0
              do jg=1,iglo
                do jl=1,ilno(jg)
                  ijl=ibeg+jl
                  if (slmo(ijl) <= 0.5) then
                    sto(ijl)=min(rtupper,sto(ijl))
                  endif
                enddo
                ibeg=ibeg+2*iglo
              enddo
            endif
            CALL AR1D(STO,IGLO,2*IGLO,ILNO,JLENF,X,IGGO)
          ENDIF

! creates proxy for sea-ice fraction
          if (YINICE == 'create') then
            RTT=273.16
            RTFREEZ=RTT-1.7
            ibeg=0
            do jg=1,iglo
              do jl=1,ilno(jg)
                ijl=ibeg+jl
                if (sto(ijl) < rtfreez .and. slmo(ijl) <= 0.5) then
                  co(ijl)=1.
                else
                  co(ijl)=0.
                endif
              enddo
              ibeg=ibeg+2*iglo
            enddo
!
            CALL AR1D(CO,IGLO,2*IGLO,ILNO,JLENF,XCO,IGGO)
!
            insec1(:)=isec1(:)
            insec1(6)=31
            isec2(1:kd2)=issec2(1:kd2)
            ISEC4(1)=IGGO

            IGRIB(1:jleng)=0.

            CALL GRIBEX(ISEC0,INSEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     *              XCO    ,IGGO,IGRIB,JLENG,IWORD,'C',Iret)
            if (iret  /=  0) then
              write(*,
     1         '(''Error encoding sea-ice'')')
              write(*,'(''iret = '',i10)') iret
              call abort
            endif

            CALL PBWRITE(IOUT,IGRIB,IWORD*JBYTLEN,IRET)
            IF (IRET < 0) THEN
              WRITE(*,'(A,I3)') ' RETURN CODE FOR PBWRITE',IRET
              CALL ABORT
            ENDIF
          endif
C
C     2.8 GRIB CODE AND WRITE
C
C
          ISEC2(1:kd2)=ISSEC2(1:kd2)
          ISEC4(1)=IGGO
C
          IGRIB(1:jLENg)=0.

          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     *              X    ,IGGO,IGRIB,JLENG,IWORD,'C',IRET)
          if (iret  /=  0) then
            write(*,
     1       '(''Error encoding parameter'',i10)') isec1(6)
            write(*,'(''iret = '',i10)') iret
            call abort
          endif

C          WRITE(*,*) ' IWORD,ISEC4(1),IGGO= ',IWORD,ISEC4(1),IGGO

          CALL PBWRITE(IOUT,IGRIB,IWORD*JBYTLEN,IRET)
          IF (IRET < 0) THEN
            WRITE(*,'(A,I3)') ' RETURN CODE FOR PBWRITE',IRET
            CALL ABORT
          ENDIF
        enddo CLAN

c          2.9        Interpolate in time to date iyymdh

        if (llmal) then
          iss=3600*ISEC1(13)
          idd=isec1(12)
          imm=isec1(11)
          iyyyy=(isec1(21)-1)*100+isec1(10)
          if (idd.ge.15) then
            imt1=imm
            imt2=1+mod(imm,12)
            iyt1=iyyyy
            if(imt2 == 1) then
              iyt2=iyt1+1
            else
              iyt2=iyt1
            endif
          else
            imt1=1+mod(imm+10,12)
            imt2=imm
            if(imt1 == 12) then
              iyt1=iyyyy-1
            else
              iyt1=iyyyy
            endif
            iyt2=iyyyy
          endif
          zt1=RTIME(iyt1,imt1,15,0)
          zt2=RTIME(iyt2,imt2,15,0)

          zt=RTIME(iyyyy,imm,idd,iss)
          zwei1=(zt2-zt)/(zt2-zt1)
          zwei2=1.-zwei1

          expt(:)=zwei1*clim(:,imt1)+zwei2*clim(:,imt2)

c            2.10     Encode GRIB

          isec1(6)=icodemo

          call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1                  expt,len,igrib,JLENG,iword,'C',iret)
          if (iret  /=  0) then
            write(*,
     1       '(''Error encoding albedo'')')
            write(*,'(''iret = '',i10)') iret
            call abort
          endif

c            2.11    Write modified GRIB record to file _mon_out

          call pbwrite(iout,igrib,iword*jbytlen,iret)
          if (iret  ==  -1) then
            write(*,'(''Error writing GRIB record'')')
            write(*,'(''iret = '',i10)') iret
            write(*,'(''icode = '',i10)') icode
            call abort
          endif
        endif

      ENDDO READ_LOOP_2

      CALL PBCLOSE(IOUT,Iret)
      IF (Iret < 0) THEN
        WRITE(*,'(A,I3)')
     1    ' RETURN CODE FOR PBCLOSE',iret
        CALL ABORT
      ENDIF

      END      

CC
CC subroutine definitions  
CC
      SUBROUTINE AR2D(PX,KGG,KLN,KGL,KLON,P2)
C
C     GOES FROM A CONTIGUOUS 1D ARRAY TO A 2D ARRAY
C
C     INPUT:  PX    REAL ARRAY                                        (KGG)
C             KGG   INTEGER DIMENSION OF ARRAY PX
C             KLN   INTEGER ARRAY NUMBER OF POINTS IN A LATITUDE ROW  (KGL)
C             KGL   INTEGER NUMBER OF LATITUDE ROWS
C             KLON  INTEGER MAXIMUM NUMBER OF POINTS IN A LATITUDE ROW
C
C     OUTPUT: P2    REAL ARRAY                                   (KLON,KGL)
C
      REAL PX(KGG),P2(KLON,KGL)
      INTEGER KLN(KGL)
C
      IPOI=0
      DO JG=1,KGL
        DO JL=1,KLN(JG)
          IPOI=IPOI+1
          P2(JL,JG)=PX(IPOI)
        ENDDO
      ENDDO
C
      RETURN
      END
      SUBROUTINE AR1D(P2,KGL,KLON,KLN,KLEN,PX,KGG)
C
C     GOES FROM A 2D ARRAY TO A CONTIGUOUS 1D ARRAY
C
C     INPUT:  P2    REAL ARRAY                                   (KLON,KGL)
C             KGG   INTEGER DIMENSION OF ARRAY PX
C             KLN   INTEGER ARRAY NUMBER OF POINTS IN A LATITUDE ROW  (KGL)
C             KGL   INTEGER NUMBER OF LATITUDE ROWS
C             KLON  INTEGER MAXIMUM NUMBER OF POINTS IN A LATITUDE ROW
C
C     OUTPUT: PX    REAL ARRAY                                       (KLEN)
C             KGG   INTEGER  NUMBER OF POINTS IN PX                   (KGG)
C
      REAL PX(KLEN),P2(KLON,KGL)
      INTEGER KLN(KGL)
C
      IPOI=0
      DO JG=1,KGL
        DO JL=1,KLN(JG)
          IPOI=IPOI+1
          PX(IPOI)=P2(JL,JG)
        ENDDO
      ENDDO
      KGG=IPOI
C
      RETURN
      END
      SUBROUTINE INTER(KGLI,KLONI,KGLO,KLONO,KLNO,KLNI,KGLOP1,KLONOP2,
     *               KLONIP1,PLTO,PXI,PSLMI,PSLMO,PORI,PORO,PXO)
C
C    THIS ROUTINE INTERPOLATES THE SST FROM ONE GG TO ANOTHER
C
C    METHOD
C
C      THE SAME AS USED FOR COMPUTING THE OROGRAPHY IN PROGRAM
C       USNAVY OF 'PREPCLIM' SYSTEM
C
C     INPUT: KGLI    INTEGER  NUMBER OF GAUSSIAN LATITUDES OF INPUT GRID
C            KLONI   INTEGER  MAX NUMBER OF POINTS IN A LAT ROW OF INPUT GRID
C            KGLO    INTEGER  NUMBER OF GAUSSIAN LATITUDES OF OUTPUT GRID
C            KLONO   INTEGER  MAX NUMBER OF POINTS IN A LAT ROW OF OUTPUT GRID
C            KLNO    INTEGER ARRAY NUMBER OF POINTS IN A LATITUDE ROW OF
C                                  OUTPUT GRID                       (KGLO)
C            KLNI    INTEGER ARRAY NUMBER OF POINTS IN A LATITUDE ROW OF
C                                  INPUT GRID                        (KGLI)
C            KGLOP1  INTEGER  KGLO+1
C            KLONOP2 INTEGER  KLONO+2
C            KLONIP1 INTEGER  KLONI+1
C            PLTO    REAL ARRAY GAUSSIAN LATITUDES OF OUTPUT GRID    (KGLO)
C            PXI     REAL ARRAY SST ON INPUT GRID              (KLONI,KGLI)
C            PSLMI   REAL ARRAY LAND SEA MASK OF INPUT GRID    (KLONI,KGLI)
C            PSLMO   REAL ARRAY LAND SEA MASK OF OUTPUT GRID   (KLONO,KGLO)
C            PORI    REAL ARRAY OROGRAPHY OF INPUT GRID        (KLONI,KGLI)
C            PORO    REAL ARRAY OROGRAPHY OF OUTPUT GRID       (KLONO,KGLO)
C
C     OUTPUT:PXO     REAL ARRAY SST ON OUTPUT GRID             (KLONO,KGLO)
C
      INTEGER KLNO(KGLO),KLNI(KGLI)
      REAL PLTO(KGLO),PXI(KLONI,KGLI),PXO(KLONO,KGLO),
     *     PSLMI(KLONI,KGLI),PSLMO(KLONO,KGLO),
     *     PORI(KLONI,KGLI),PORO(KLONO,KGLO)
C
      REAL ZLTBO(KGLOP1),ZLWE(KLONOP2),ZORII(KLONO,KGLO),ZTWT(KLONO),
     *     ZBE(KLONIP1),ZBW(KLONIP1)
C
C     1.  GRID RELATED QUANTITIES AND CONSTANTS
C
      ZPI=2.*ASIN(1.)
      ZG=9.80665
      ZRTC=.65/100.        !RATE OF TEMPERATURE CHANGE WITH HEIGHT
C     LATITUDE BOUNDARIES FOR TARGET GRID
      ZLTBO(1)=0.
      DO J=2,KGLO
        ZLTBO(J)=0.5*(1.0-0.5*(SIN(PLTO(J)*ZPI/180.)+
     *         SIN(PLTO(J-1)*ZPI/180.)))
      ENDDO
      ZLTBO(KGLOP1)=1.
C
C     2.  LOOP FOR THE TARGET GRID
C
      IREAD=1
      IUSN=0
      IIREAD=0
      OUTG_LOOP: DO JRO=1,KGLO
C
C     2.1  PRELIMINARY INFO FOR THE PRESENT ROW
C
        IPNT=KLNO(JRO)
C      PRINT *,'   TARGET GRID ROW=',JRO,'  N. OF POINTS=',IPNT
        IPNTP1=IPNT+1
        IPNTP2=IPNT+2
C       LATITUDE BOUNDARIES FOR THE PRESENT OUTPUT ROW
        ZPLN=ZLTBO(JRO)
        ZPLS=ZLTBO(JRO+1)
C       LONGITUDE BOUNDARIES FOR EACH POINT OF THE PRESENT ROW
C        WITH ONE POINT OF WRAP-AROUND
        DO J=1,IPNTP2
          ZLWE(J)=(J-1.5)/FLOAT(IPNT)
        ENDDO
        ZORII(1:IPNT,JRO)=0.
        PXO(1:IPNT,JRO)=0.
        ZTWT(1:IPNT)=0.
C
C       2.2   LOOP FOR THE INPUT GRID
C
        ING_LOOP: DO
          IF(IREAD == 1) THEN
            IUSN=IUSN+1
            ZBN=0.5*(1.-COS(ZPI*(IUSN-1)/FLOAT(KGLI)))
            ZBS=0.5*(1.-COS(ZPI*IUSN/FLOAT(KGLI)))
C        LONGITUDINAL BOUNDARIES FOR INPUT GRID
            DO J=1,KLNI(IUSN)+1
              ZBW(J)=(J-1.5)/FLOAT(KLNI(IUSN))
              ZBE(J)=(J-0.5)/FLOAT(KLNI(IUSN))
            ENDDO
            zbw(1)=0.
            zbe(KLNI(IUSN)+1)=1.
C         PRINT *,'  READ ROW ',IUSN,' OF INPUT FILE'
          ENDIF
          ZNSWT=(MAX(ZPLN,MIN(ZPLS,ZBS))-MIN(ZPLS,MAX(ZPLN,ZBN)))
     *     /(ZPLS-ZPLN)
C
C     2.3  LOOP OVER POINTS OF OUTPUT GRID
C
          DO JL=1,IPNTP1
            ZPLW=ZLWE(JL)
            ZPLE=ZLWE(JL+1)
            IL=JL
            IF(JL == IPNTP1) IL=1
            DO JU=1,KLNI(IUSN)+1
              IU=JU
              IF(JU == KLNI(IUSN)+1) IU=1
              if((Pslmo(il,JRO) > 0.5 .and. Pslmi(iu,IUSN) > 0.5)
     &         .or.(Pslmo(il,JRO) <= 0.5 .and. Pslmi(iu,IUSN) <= 0.5))
     &          then
                zfac=1.
              else
                zfac=0.2
              endif
              ZWEWT=(MAX(ZPLW,MIN(ZPLE,ZBE(JU)))-
     2         MIN(ZPLE,MAX(ZPLW,ZBW(JU))))/(ZPLE-ZPLW)
              zlwt=zwewt*znswt*zfac
              ztwt(IL)=ztwt(IL)+zlwt
              Zorii(il,JRO)=Zorii(il,JRO)+PORI(iu,iusn)*zlwt
              ZFLDW=PXI(IU,IUSN)*zlwt
              PXO(IL,JRO)=PXO(IL,JRO)+ZFLDW
            ENDDO
          ENDDO
C
C     2.4  OROGRAPHY CORRECTION
C
          IF(ZBS.GE.ZPLS) THEN
            do jl=1,ipnt
              if(ztwt(jl) > 0.) then
                ZorIi(jl,JRO)=Zorii(jl,JRO)/ztwt(jl)
                ZCORTS=-ZRTC*(Poro(jl,JRO)-Zorii(jl,JRO))/ZG
                PXO(jl,JRO)=PXO(jl,JRO)/ztwt(jl)
                PXO(jl,JRO)=PXO(jl,JRO)+ZCORTS
              else
                print *,'  NULL WEIGHT FOR POINT ',jl,' OF ROW ',JRO
                call abort
              endif
            ENDDO
            IREAD=0
            CYCLE OUTG_LOOP
          ENDIF
          IREAD=1
        ENDDO ING_LOOP
      ENDDO OUTG_LOOP
C

      RETURN
      END


C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      INTEGER FUNCTION getopt(y_optstr, y_optarg)
      CHARACTER*(*)           y_optstr, y_optarg

      CHARACTER*512           y_arg
      CHARACTER*1             y_opt
      LOGICAL                 ll_endopts

      COMMON/gopt_com1/ initial  ,n_args  ,n_arg   ,ndx_arg ,ll_endopts
      COMMON/gopt_com2/ y_arg

C  Initialise on 1st. call
C  -----------------------

      IF (initial  /=  123456) THEN
         initial    = 123456
         n_args     = iargc()
         n_arg      = 0
         ndx_arg    = 0
         ll_endopts = .FALSE.
      ENDIF

      y_optarg = ' '

C  Get length of "y_optstr"
C  ------------------------

      l_optstr = 0
      DO 10 i = len(y_optstr), 1, -1
      IF (y_optstr(i : i)  /=  ' ') THEN
         l_optstr = i
         GOTO 20
      ENDIF
   10 CONTINUE
   20 CONTINUE

C  If already at end of options, return
C  ------------------------------------

      IF ((n_arg  >  n_args) .OR. ll_endopts) THEN
         ll_endopts = .TRUE.
         getopt = -1
         RETURN
      ENDIF

C  If we need to get the next argument, do so. Check for end of options
C  --------------------------------------------------------------------

      IF (ndx_arg  ==  0) THEN
         n_arg = n_arg + 1

         IF (n_arg  >  n_args) THEN
            ll_endopts = .TRUE.
            getopt     = -1
            RETURN
         ENDIF

         y_arg   = ' '
         CALL getarg(n_arg, y_arg)
         ndx_arg = 1

         IF (y_arg(1 : 1)  /=  '-') THEN
            ll_endopts = .TRUE.
            getopt     = -1
            RETURN

         ELSE IF (y_arg  ==  '--') THEN
            ll_endopts = .TRUE.
            n_arg      = n_arg + 1
            y_arg      = ' '
            IF (n_arg .LE. n_args) THEN
               CALL getarg(n_arg, y_arg)
            ENDIF
            getopt     = -1
            RETURN
         ENDIF
         ndx_arg = 2
      ENDIF

C  We have an option, now see if it is valid
C  -----------------------------------------

      y_opt   = y_arg(ndx_arg : ndx_arg)
      ndx_opt = index(y_optstr, y_opt)

      IF (ndx_opt  ==  0) THEN
         ndx_arg = ndx_arg + 1
         IF (y_arg(ndx_arg : )  ==  ' ') THEN
            ndx_arg = 0
         ENDIF
         getopt = ichar(y_opt)
         RETURN
      ENDIF

C  We have a valid option, see if it should have an argument
C  ---------------------------------------------------------

      ndx_arg = ndx_arg + 1
      IF (y_arg(ndx_arg :)  ==  ' ') THEN
         ndx_arg = 0
      ENDIF

      IF (ndx_opt  ==  l_optstr) THEN
         getopt = ichar(y_opt)
         RETURN
      ELSE IF (y_optstr(ndx_opt + 1 : ndx_opt + 1)  /=  ':') THEN
         getopt = ichar(y_opt)
         RETURN
      ENDIF


C  A valid option with an argument
C  -------------------------------

      IF (ndx_arg  ==  0) THEN
         IF (n_arg  ==  n_args) THEN
            ll_endopts = .TRUE.
            getopt     = 0
            RETURN
         ENDIF

         n_arg = n_arg + 1
         y_arg = ' '
         call getarg(n_arg, y_arg)
         ndx_arg = 1
         ll_endopts = n_arg  ==  n_args
      ENDIF

      y_optarg = y_arg(ndx_arg : )
      ndx_arg  = 0
      getopt   = ichar(y_opt)

      RETURN
      END

      INTEGER FUNCTION getoarg(y_argbuf)
      CHARACTER*(*)            y_argbuf

      CHARACTER*512           y_arg
      LOGICAL                 ll_endopts

      COMMON/gopt_com1/ initial  ,n_args  ,n_arg   ,ndx_arg ,ll_endopts
      COMMON/gopt_com2/ y_arg

      y_argbuf = ' '

      IF (initial  /=  123456) THEN
         getoarg = -1
         RETURN
      ENDIF

      IF (.NOT. ll_endopts) THEN
         getoarg = -1
         RETURN
      ENDIF

      IF (n_arg  >  n_args) THEN
         getoarg = 0
         RETURN
      ENDIF

      CALL getarg(n_arg, y_arg)

      y_argbuf = y_arg
      n_arg    = n_arg + 1
      getoarg  = 1

      RETURN
      END

C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
