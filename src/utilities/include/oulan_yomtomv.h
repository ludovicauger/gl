! 
!  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
!  ----------    messages et de variables
!
!  Ph. Caille      09.01.1996
!  modifications : 31.07.2001  Ph. C.  extraction des RADOMEH
!                  07.02.2006 : F. Guillaume : GPSSOL
!                  12/06/2007 : F. Guillaume : PAOB pour Aladin Reunion
!-----------------------------------------------------------------------------------------
      CHARACTER CDTPMBDM(JPNMXTO)*10
      INTEGER   NVNUMB(JPNUMV)

      COMMON / YOMTPO    / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     &                     NSATEM,NPAOB,NRAWRA

      COMMON / YOMTPM    / NSRSCD,NATSCD,NSYRCD,NSHSCD,NABSCD,NSHRED,
     &                     NATSHS,NRADOH,NAIRCD,NCODAR,NCOLBA,NAMDAR,
     &                     NACARS,NSIMAI,NSTBCD,NSTB86,NSST  ,NSTB87,
     &                     NDRBCD,NBATHY,NTESAC,NDERS1,NLDTCD,NSHTCD,
     &                     NTDROP,NROCOB,NROCSH,NMBTMP,NSIMTE,NLDPCD,
     &                     NSHPCD,NWPPCD,NEWPCD,NMBPLT,NSTMCD,NSTOVS,
     &                     NSTRO3,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     &                     NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NTYPHO,
     &                     NSCAT1,NSCAT2,NSCAT3,NSCAT4,NRARA1,NSCATT,
     &                     NPGPS

      COMMON / YOMVCO    / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC

      COMMON / YOMTPV    / NVNUMB

      COMMON / YOMTPMBDM / 
     &  N_SYNOP,N_SHIP,N_SYNOR,N_RADOMEH,N_AIREP,N_AMDAR,N_ACAR,
     &  N_SATOB,N_SATGEO,N_BUOY,N_BATHY,N_TESAC,N_TEMP,N_TEMPSHIP,
     &  N_TEMPDROP,N_TEMPMOBIL,N_PILOT,N_PILOTSHIP,N_PILOTMOBIL,
     &  N_EUROPROFIL,N_PROFILER,N_SATEM,N_TOVS120,N_ATOVS,N_TOVSHIRS,
     &  N_TOVSMSU,N_TOVSAMSUA,N_TOVSAMSUB,N_CYCLONE,N_SSMI,N_SSMICE,
     &  N_ERS1UWI,N_AIRSBT,N_GPSSOL,N_PAOBREU

      COMMON / YOMCTPM   / CDTPMBDM
!-----------------------------------------------------------------------------------------
