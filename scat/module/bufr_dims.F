      MODULE BUFR_DIMS

      IMPLICIT NONE

c     Dimensions for BUFR arrays

      REAL,    PARAMETER :: RVIND = 1.7E38

      INTEGER, PARAMETER ::
     &                JPSUP=9,
     &                JPSEC0=3,
     &                JPSEC1=40,
     &                JPSEC2=4096,
     &                JPSEC3=4,
     &                JPSEC4=2,
     &                JPELEM=20000,
     &                JPVALS=360000,
     &                JPCVALS=1000,
     &                JBUFL=64000
C
      INTEGER      :: NVDIM1,KBUFF(JBUFL),KBUFL,KTDLEN,
     &                KTDEXP(JPELEM),NSUP(JPSUP),KTDLST(JPELEM),
     &                NSEC0(JPSEC0),NSEC1(JPSEC1),NSEC2(JPSEC2),
     &                NSEC3(JPSEC3),NSEC4(JPSEC4)
      REAL         :: VALUES(JPVALS)
      CHARACTER*24 :: CUNITS(JPELEM)
      CHARACTER*64 :: CNAMES(JPELEM)
      CHARACTER*80 :: CVALS(JPCVALS)

      END MODULE BUFR_DIMS
