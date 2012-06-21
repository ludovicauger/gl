      MODULE YOMFPIOE
      IMPLICIT NONE
      SAVE

! LIOFPEP  : switch for IO on              phys. over extension zone
! LIOFPED  : switch for IO on              dyn.  over extension zone
! LIOFPEZO : switch for IO on              clim. over extension zone
! LIOFP2 : switch for IO on auxilary buffer #2
! CIOFPEP  : pathname for workfile on      physical fields over EZONE
! CIOFPED  :          "                    dynamical      "
! CIOFPE   :          "                    climatological
! CIOFP2   :          "                    auxilary buffer #2
! NIOFPEP  : MIO PACKAGE FILE REFERENCE FOR phys.         "
! NIOFPED  :          "                     dyn.          "
! NIOFPE   :          "                     clim.         "
! NIOFP2   :          "                     auxilary buffer #2
! NIOBFFPED: NUMBER OF BUFFERS FOR IO ON    dyn.
! NIOBFFPEP: NUMBER OF BUFFERS FOR IO ON    phys.
! NIOBFFPE : NUMBER OF BUFFERS FOR IO ON    clim.
! NIOBFFP2 : NUMBER OF BUFFERS FOR IO ON    auxilary buffer #2
! NBLIOEPFP: BUFFER LENGTH FOR IO ON        phys.         "
! NBLIOEDFP:          "                     dyn.          "
! NBLIOFPE :          "                     clim.         "
! NBLIOFP2 :          "                     auxilary buffer #2
! NPCKFFP2 : PACKING FACTOR FOR auxilary buffer #2
! NEXPBFP2 : NUMBER OF BITS FOR EXP. WHEN PACKING auxilary buffer #2
! other descriptors are same for ezone i/o scheme

      LOGICAL LIOFPEP
      LOGICAL LIOFPED
      LOGICAL LIOFPEZO
      LOGICAL LIOFP2
      CHARACTER*120 CIOFPEP     
      CHARACTER*120 CIOFPED
      CHARACTER*120 CIOFPE
      CHARACTER*120 CIOFP2
      INTEGER NIOFPEP
      INTEGER NIOFPED
      INTEGER NIOFPE
      INTEGER NIOFP2
      INTEGER NBLIOEPFP
      INTEGER NBLIOEDFP
      INTEGER NBLIOFPE
      INTEGER NBLIOFP2
      INTEGER NIOBFFPED
      INTEGER NIOBFFPEP 
      INTEGER NIOBFFPE
      INTEGER NIOBFFP2
      INTEGER NPCKFFPE
      INTEGER NPCKFFP2
      INTEGER NEXPBFPE
      INTEGER NEXPBFP2
      END MODULE YOMFPIOE
