      SUBROUTINE APP3V(LD4V,KVIND,RVIND &
                     ,KELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
                     ,KA3VFIFL,KA3VFGFL,KA3VDPFL,KA3VQCFL,KA3VBLFL &
                     ,KA3VDTEV,KA3VBLEV,KA3VSYDTEV,KA3VDTST &
                     ,KA3VHRFGDEP,KA3VFC1DEP,KA3VFC2DEP &
                     ,KA3VLRANDEP,KA3VHRANDEP,KA3VPGE &
                     ,KA3VFGER,KA3VOBER,KA3VPEER,KA3VFIER,KA3VREER &
                     ,LDFAIL)
      IMPLICIT LOGICAL (L)
      DIMENSION KBOXR(*),VALS(*)
      ROMF     =32.
      ROMA     =33.
      RSIMFC1  =1001.
      RSIMFC2  =1002.
      RSIMLAST =999.
      RUPDFIRST=1.
      RUPDLAST =9.
      IPGENAPP =3
      IPSTATCD =4
      IPUPDNO  =5
      IPSIMNO  =6
      IF(LD4V) THEN
        R3VFLAG =66.
        R3VEVENT=67.
        R3VDEPAR=65.
      ELSE
        R3VFLAG  =62.
        R3VEVENT =63.
        R3VDEPAR =61.
      ENDIF
      RFGER=32.
      ROBER=33.
      RPEER=34.
      RFIER=35.
      RREER=36.
      KA3VFIFL=KVIND               ! Final QC Flag
      KA3VFGFL=KVIND               ! Fg QC flag
      KA3VDPFL=KVIND               ! Departure flag
      KA3VQCFL=KVIND               ! VarQC flag
      KA3VBLFL=KVIND               ! Blacklist flag
      KA3VDTEV=KVIND               ! Datum event flags
      KA3VBLEV=KVIND               ! Blacklist event
      KA3VSYDTEV=KVIND             ! SYNOP datum status event
      KA3VDTST=KVIND               ! Datum status
      KA3VHRFGDEP=KVIND            ! High resolution FG departure  (Before Ts and Tstratosphere replaced)
      KA3VFC1DEP=KVIND             ! High resolution FG departure  (After ..)
      KA3VFC2DEP=KVIND             ! Low resolution Obs-FG
      KA3VLRANDEP=KVIND            ! Low resolution Obs-AN
      KA3VHRANDEP=KVIND            ! High resolution Obs-AN
      KA3VPGE=KVIND                ! Probability of Gross error (VarQC output)
      KA3VFGER=KVIND               ! FG error
      KA3VOBER=KVIND               ! Observation error
      KA3VPEER=KVIND               ! Persistance error
      KA3VFIER=KVIND               ! Final observation error
      KA3VREER=KVIND               ! Representativeness error
      DO ja=1,KAPP
        iboxr=KVIND
        IADD=(ja-1)*KLEN
        DO JE=KBOX,1,-1
          IF(KBOXR(JE+IADD).NE.KVIND  .AND. &
            KBOXR(JE+IADD).NE.     0 .AND.  &
            KBOXR(JE+IADD).NE.222000 .AND. &
            KBOXR(JE+IADD).NE.  1031 .AND. &
            KBOXR(JE+IADD).NE.  1032 .AND. &
            KBOXR(JE+IADD).NE.  1201 .AND. &
            KBOXR(JE+IADD).NE.  8024 .AND. &
            KBOXR(JE+IADD).NE. 33210 .AND. &
            KBOXR(JE+IADD).NE. 33211      ) THEN
            iboxr=KBOXR(JE+IADD)
            iboxr1=KBOXR(JE)
            GOTO 222
          ENDIF
        ENDDO
 222    continue
        IF(VALS(IPGENAPP+IADD).EQ.R3VFLAG) THEN
          IF(IBOXR.EQ.33209) KA3VFIFL=ja
          IF(IBOXR.EQ.33208) KA3VFGFL=ja
          IF(IBOXR.EQ.33207) KA3VDPFL=ja
          IF(IBOXR.EQ.33206) KA3VQCFL=ja
          IF(IBOXR.EQ.33205) KA3VBLFL=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VEVENT) THEN
          IF(IBOXR.EQ.33236) KA3VDTEV=ja
          IF(IBOXR.EQ.33249) KA3VBLEV=ja
          IF(IBOXR.EQ.33237) KA3VSYDTEV=ja
          IF(IBOXR.EQ.33234) KA3VDTST=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.33250) THEN
          KA3VPGE=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008023) THEN
          IF(VALS(IPSTATCD+IADD).EQ.RFGER) THEN
            KA3VFGER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROBER) THEN
            KA3VOBER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RPEER) THEN
            KA3VPEER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RFIER) THEN
            KA3VFIER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RREER) THEN
            KA3VREER=ja
!-- Special case for Paddies... RFGER etc not given!
          ELSE
            KA3VFGER=ja
            KA3VREER=ja-1
            KA3VPEER=ja-2
            KA3VOBER=ja-3
            KA3VFIER=ja-4
          ENDIF
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008024) THEN
          IF(VALS(IPSTATCD+IADD).EQ.ROMF) THEN
            KA3VHRFGDEP=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROMA) THEN
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
!-- Special case for Paddies... ROMA and ROMF not given!
          ELSE
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RVIND) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RVIND) KA3VHRFGDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
      LDFAIL=KA3VFIFL   .EQ.KVIND .OR. &
            KA3VFGFL   .EQ.KVIND .OR. &
            KA3VDPFL   .EQ.KVIND .OR. &
            KA3VQCFL   .EQ.KVIND .OR. &
            KA3VBLFL   .EQ.KVIND .OR. &
            KA3VDTEV   .EQ.KVIND .OR. &
            KA3VBLEV   .EQ.KVIND .OR. &
            KA3VDTST   .EQ.KVIND .OR. &
            KA3VHRFGDEP.EQ.KVIND .OR. &
            KA3VFC1DEP .EQ.KVIND .OR. &
            KA3VFC2DEP .EQ.KVIND .OR. &
            KA3VLRANDEP.EQ.KVIND .OR. &
            KA3VHRANDEP.EQ.KVIND .OR. &
            KA3VPGE    .EQ.KVIND .OR. &
            KA3VFGER   .EQ.KVIND .OR. &
            KA3VOBER   .EQ.KVIND .OR. &
            KA3VPEER   .EQ.KVIND .OR. &
            KA3VFIER   .EQ.KVIND .OR. &
            KA3VREER   .EQ.KVIND
!
      RETURN
      END
