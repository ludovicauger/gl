!     ------------------------------------------------------------------
 
! - Time functions
!   the descriptions are in the annex 1 of the documentation

! TIME

! NDD   : extraxt dd from ccaammdd
! NMM   : extract mm from ccaammdd
! NAA   : extract aa from ccaammdd
! NCCAA : extract ccaa from ccaammdd
! NAMD  : extract aammdd from ccaammdd
! NCTH  : turn seconds into hours
! RTIME : returns the time of the model (in seconds of course!)
      
      INTEGER NDD,NMM,NCCAA,NAA,NAMD,NCTH,NZZAA,NZZMM
      REAL RJUDAT,RTIME
      INTEGER KGRDAT,KSEC,KAAAA,KMM,KDD,KSS

      NDD(KGRDAT)  =MOD(KGRDAT,100)
      NMM(KGRDAT)  =MOD((KGRDAT-NDD(KGRDAT))/100,100)
      NCCAA(KGRDAT)=KGRDAT/10000
      NAA(KGRDAT)=MOD(NCCAA(KGRDAT),100)
      NAMD(KGRDAT)=MOD(KGRDAT,1000000)
      NCTH(KSEC)=KSEC/3600

      NZZAA(KAAAA,KMM)=KAAAA-( (1-ISIGN(1,KMM-3))/2 )
      NZZMM(KMM)=KMM+6*(1-ISIGN(1,KMM-3))
      RJUDAT(KAAAA,KMM,KDD)=1720994.5 + FLOAT(
     &   2-NZZAA(KAAAA,KMM)/100 + (NZZAA(KAAAA,KMM)/100)/4
     & + INT(365.25*FLOAT(NZZAA(KAAAA,KMM)))
     & + INT(30.601*FLOAT(NZZMM(KMM)+1))
     & + KDD)
      RTIME(KAAAA,KMM,KDD,KSS)=(RJUDAT(KAAAA,KMM,KDD)-2451545.)
     &     *RDAY+FLOAT(KSS)
!    -------------------------------------------------------------
