      SUBROUTINE INVERT_OWIND(XDAT,WIND)

      USE OINVERT
      USE DATSTAT
      USE OSCAT_WIND
      USE OSCAT_BUFR

      IMPLICIT NONE

      TYPE (DSTAT) :: XDAT(NWVC,NANT,NVALS)
      TYPE (OWIND) :: WIND(NWVC)

      INTEGER      :: IANT,IWVC,ISEL,IWIND,IMIS,NSIG

C   - ---------------------------------------------------------------
      DO IWVC=1,NWVC ; DO IANT=1,NANT
         nsig=xdat(iwvc,iant,jsig)%nd
         imis=1 ; if(nsig>0)imis=0

         s0_usable(1,iant,iwvc)=imis
         s0       (1,iant,iwvc)=xdat(iwvc,iant,jsig)%xm
         Theta    (1,iant,iwvc)=xdat(iwvc,iant,jinc)%xm
         Azimuth  (1,iant,iwvc)=xdat(iwvc,iant,jazi)%xm
         ka       (1,iant,iwvc)=xdat(iwvc,iant,jkpa)%xm
         kb       (1,iant,iwvc)=xdat(iwvc,iant,jkpb)%xm
         kc       (1,iant,iwvc)=xdat(iwvc,iant,jkpc)%xm

         if (imis==0) then
            if (ls0bias)
     +      s0(1,iant,iwvc)=s0(1,iant,iwvc)-db(iant,iwvc)
            s0(1,iant,iwvc)=10.**(s0(1,iant,iwvc)/10.)
            kc(1,iant,iwvc)=10.**(kc(1,iant,iwvc)/10.)
            kb(1,iant,iwvc)=0.0           ! Do NOT use at the moment
            kc(1,iant,iwvc)=0.0           ! Do NOT use at the moment
         endif
      ENDDO          ; ENDDO
C   - ---------------------------------------------------------------

      call oscat_invert50

c -   convert oceanographic to meteorological convention
      do iwvc=1,nwvc
         do iwind=1,nWsolval(iwvc)
            wdir(iwind,iwvc) = mod(wdir(iwind,iwvc)+900.,360.)
         end do
      end do

      DO IWVC=1,NWVC
         WIND(IWVC)%NSOL=nWsolval(IWVC)
         WIND(IWVC)%ISEL=1
         WIND(IWVC)%IWVC_QCFLAG=0
         WIND(IWVC)%WSPEED(1:NAMB)= wspd (1:NAMB,IWVC)
         WIND(IWVC)%DSPEED(1:NAMB)= 0.0
         WIND(IWVC)%WDIREC(1:NAMB)= wdir (1:NAMB,IWVC)
         WIND(IWVC)%DDIREC(1:NAMB)= 0.0
         WIND(IWVC)%XMLE  (1:NAMB)= wdist(1:NAMB,IWVC)*XMLE_SCALE
         CALL UPDATE_WINDSTAT(WIND(IWVC)%NSOL,IWVC)
      ENDDO

      END
C   - ---------------------------------------------------------------
