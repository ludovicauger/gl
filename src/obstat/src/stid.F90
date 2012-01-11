      SUBROUTINE STID(NMDI,KBOBTYP,KBCDTYP,IPWMOBN,IPSTID &
                    ,KVALS,PVALUES,CDVALS,CDSTID,KOBTYPE)
      REAL PVALUES(KVALS)
      INTEGER NOUT
      CHARACTER*8  CDSTID,CLBLANK,CLSTID1,CLSTID2
      CHARACTER*80 CDVALS(KVALS)
!
      NOUT=6
      RMDB    = 1.7E38
      EPSBUFR = 1.E-10
      RUPMLIM = RMDB+EPSBUFR
      RDWMLIM = RMDB-EPSBUFR
!
!*          1.1    LAND SURFACE
!
      NBOTLSUR   =   0
      NBLSST     =   6
!
!*          1.1.1  SYNOP (NORMAL)
!
      NBLSSTSY   =   1
!
!*          1.1.2  SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH1   =   2
!
!*          1.1.3  ABBREVIATED SYNOP (NORMAL)
!
      NBLSSTSA   =   9
!
!*          1.1.4  ABBREVIATED SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH2   =  10
!
!*          1.1.5  AUTOMATIC LAND SYNOP (NORMAL)
!
      NBLSSTAS   =   3
!
!*          1.1.6  AUTOMATIC LAND SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH3   =   4
!
!*          1.2    SEA SURFACE
!
      NBOTSSUR   =   1
      NBSSST     =   7
!
!*          1.2.1  DRIBU 1
!
      NBSSSTD1   =  21
!
!*          1.2.2  AUTOMATIC SHIP
!
      NBSSSTAS   =  13
!
!*          1.2.3  REDUCED SHIP
!
      NBSSSTRS   =  19
!
!*          1.2.4  SHIP 1
!
      NBSSSTS1   =  11
!
!*          1.2.5  SHIP 2
!
      NBSSSTS2   =   9
!
!*          1.2.6  DRIBU 2 (BATHY)
!
      NBSSSTD2   =  22
!
!*          1.2.7  DRIBU 3 (TESAC)
!
      NBSSSTD3   =  23
!
!*          1.3    UPPER AIR SOUNDINGS
!
      NBOTUPAS   =   2
      NBUAST     =   7
!
!*          1.3.1  PILOT
!
      NBUSSTPI   =  91
!
!*          1.3.2  PILOT SHIP
!
      NBUSSTPS   =  92
!
!*          1.3.3  WIND PROFILERS
!
      NBUSSTWP   =  95
!
!*          1.3.4  TEMP SHIP
!
      NBUSSTTS   = 102
!
!*          1.3.5  TEMP DROP SONDE
!
      NBUSSTTD   = 103
!
!*          1.3.6  MOBILE TEMP
!
      NBUSSTTM   = 106
!
!*          1.3.7  TEMP
!
      NBUSSTTE   = 101
!
!*          1.4    SATELLITE SOUNDINGS
!
      NBOTSATS   =   3
      NBSMST     =  11
!
!*          1.4.1  HIGH RESOLUTION TOVS
!
      NBSSTHT1   =   0
      NBSSTHT2   =  51
!
!*          1.4.2  PAOB
!
      NBSSTPAO   = 161
!
!*          1.4.3  SATEM, LOW LEVEL TEMPERATURES
!
      NBSSTSLT   =  61
!
!*          1.4.4  SATEM, PWC
!
      NBSSTSPW   =  62
!
!*          1.4.5  SATEM, HIGH LEVEL TEMPERATURES
!
      NBSSTSHT   =  63
!
!*          1.4.6  MERGED SATEM
!
      NBSSTSME   =  65
!
!*          1.4.7  250KM TOVS, LOW LEVEL TEMPERATURES
!
      NBSSTTLT   =  71
!
!*          1.4.8  250KM TOVS, PWC
!
      NBSSTTPW   =  72
!
!*          1.4.9  250KM TOVS, HIGH LEVEL TEMPERATURES
!
      NBSSTTHT   =  73
!
!*          1.4.10 MERGED 250KM TOVS
!
      NBSSTTME   =  75
!
!*          1.5    AIREPS
!
      NBOTAIRE   =   4
      NBAIST     =   4
!
!*          1.5.1  AIREP
!
      NBAISTAI   = 142
!
!*          1.5.2  COLBA
!
      NBAISTCO   = 143
!
!*          1.5.3  AMDAR
!
      NBAISTAM   = 144
!
!*          1.5.4  ACARS
!
      NBAISTAC   = 145
!
!*          1.6    SATOBS
!
      NBOTSATO   =   5
      NBSAST     =   4
!
!*          1.6.1  TEMPERATURE+WIND SATOBS
!
      NBSOSTTW   =  82
!
!*          1.6.2  WIND ONLY SATOBS
!
      NBSOSTWO   =  83
!
!*          1.6.3  TEMPERATURE ONLY SATOB 1
!
      NBSOSTT1   =  84
!
!*          1.6.4  TEMPERATURE ONLY SATOB 2
!
      NBSOSTT2   =  85
!
!*          1.7    ERS-1
!
      NBOTERS1   =  12
      NBERST     =   2
      NBSSMI     =  127
!
!*          1.7.1  ERS-1
!
      NBERST01   =   8
!
!*          1.7.2  ERS-1
!
      NBERST02   = 122
!
!*          1.8    PAOB
!
      NBOTPAOB   =  253
      NBPAST     =    1
!
!*          1.8.1  PAOB
!
      NBPAST01   = 164
!
!*          2.3         STATION ID
!
      ISTWBL= ipwmobn
      ISTID = ipstid
      CDSTID = '        '
      KOBTYPE=99
!
!*          2.3.1       LAND SURFACE OBS.
!
      IF(KBOBTYP.EQ.NBOTLSUR)                      THEN
         KOBTYPE=1
         IF(ISTID .NE.NMDI.AND. &
           ISTWBL.NE.NMDI     )                      THEN
            IBL    = NINT(PVALUES(ISTWBL))
            IST    = NINT(PVALUES(ISTID ))
            KSTID  = IBL*1000 + IST
            WRITE(CDSTID,'(3X,I5.5)') KSTID
         ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR LAND SURFACE OBS.'')')
            STOP 'endrun'
         ENDIF
      ENDIF
!
!*          2.3.2       SEA SURFACE OBS.
!
      IF(KBOBTYP.EQ.NBOTSSUR)                      THEN
!
!*          2.3.2.1     DRIBUS
!
         IF(KBCDTYP.EQ.NBSSSTD1)                      THEN
            KOBTYPE=4
            IF(ISTID.NE.NMDI)                            THEN
               IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                       PVALUES(ISTID).LE.RUPMLIM     )) THEN
                  KSTID=NINT(PVALUES(ISTID))
                  WRITE(CDSTID,'(3X,I5.5)') KSTID
               ENDIF
            ENDIF
!
!*          2.3.2.2     SHIPS
!
         ELSE
            KOBTYPE=1
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN=MOD(ICHAR,1000)
               IPOS=ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.3       UPPERAIR SOUNDINGS
!
      IF(KBOBTYP.EQ.NBOTUPAS)                  THEN  
!
!*          2.3.3.1     LAND PILOT
!
         IF(KBCDTYP.EQ.NBUSSTPI)                  THEN  
            KOBTYPE=6
            IF(ISTID .NE.NMDI.AND. &
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR LAND PILOT OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.2     SHIP PILOT
!
         ELSE IF(KBCDTYP.EQ.NBUSSTPS)             THEN  
            KOBTYPE=6
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.3     WIND PROFILER
!
         ELSE IF(KBCDTYP.EQ.NBUSSTWP)             THEN  
            KOBTYPE=6
            IF(ISTID .NE.NMDI.AND. &
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED  FOR WIND PROFILER OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.4     LAND TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTE)             THEN  
            KOBTYPE=5
            IF(ISTID .NE.NMDI.AND. & 
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED  FOR LAND TEMP OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.5     SHIP TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTS)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.6     DROP TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTD)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.7     MOBILE TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTM)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.6       AIREP
!
      IF(KBOBTYP.EQ.NBOTAIRE)                  THEN  
         KOBTYPE=2
         IF(ISTID.NE.NMDI)                        THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               ICHAR = NINT(PVALUES(ISTID))
               ILEN  = MOD(ICHAR,1000)
               IPOS  = ICHAR/1000
!
               CLBLANK='        '
               IF(ILEN.LT.8)                                THEN
                  ILM=8-ILEN
                  CLSTID1=CLBLANK(1:ILM) // CDVALS(ISTID)(1:ILEN)
               ELSE
                  CLSTID1=CDVALS(ISTID)(1:8)
               ENDIF
!
               IBL=INDEX(CLSTID1,' ')
               IF(IBL.GT.1.AND.IBL.LE.8)                 THEN
                  ILN1=9-IBL
                  ILN2=IBL-1
                  CLSTID2=CLBLANK(1:ILN1) // CLSTID1(1:ILN2)
               ELSE
                  CLSTID2=CLSTID1
               ENDIF
               CDSTID = CLSTID2
               KSTID  = 0
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.7       SATOB
!
      IF(KBOBTYP.EQ.NBOTSATO)                      THEN  
         KOBTYPE=3
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(5X,I3.3)') KSTID
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.9       PAOB
!
      IF(KBOBTYP.EQ.NBOTPAOB)                      THEN  
         KOBTYPE=8
         KSTID  = 0
         CDSTID = '    PAOB'
      ENDIF
!
!*          2.3.10      SCATERROMETER
!
      IF(KBOBTYP.EQ.NBOTERS1)                      THEN
         IF(KBCDTYP.EQ.NBSSMI) THEN
           KOBTYPE=7
         ELSE
           KOBTYPE=9
         ENDIF
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.11      SATELLITE SOUNDING
!
      IF(KBOBTYP.EQ.NBOTSATS)                      THEN
         KOBTYPE=7
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(I8)') KSTID
            ENDIF
!
!*          2.3.11.1    ABORT IT
!
         ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR SATELLITE SOUNDING OBS.'')')
            STOP 'endrun'
         ENDIF
      ENDIF
!
      RETURN
      END
