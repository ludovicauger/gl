C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSTB86,NSTB87,NSST  ,NDRBCD,
     S                   NBATHY,NTESAC,NDERS1,NLDTCD,NSHTCD,NTDROP,
     S                   NROCOB,NROCSH,NMBTMP,NSIMTE,NLDPCD,NSHPCD,
     S                   NWPPCD,NEWPCD,NMBPLT,NSTMCD,NSTOVS,NSTDWL,
     S                   NSTTOV,NGTSTB,NGTST1,NGTST2,NGTHRB,NGTHR1,
     S                   NGTHR2,NSSMI ,NPABCD,NSCAT1,NSCAT2,NSCAT3,
     S                   NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
