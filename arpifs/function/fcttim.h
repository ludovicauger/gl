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
