C      /GEOSEA/
C      28/03/95
C
C     Contains the sea geometry
      REAL RZV(JPNSL2),RZW(JPNSL2),RZVWSQ(JPNSL2)
      REAL ANGGAM(JPNSL2,JPIANG),ANGZEN(JPNSL2,JPIANG)
      REAL RWF(JPNSL2,JPIANG),RCS2(JPNSL2,JPIANG)
      REAL DIA(JPNSL2,JPIANG),DZA(JPNSL2,JPIANG)
      INTEGER MIA(JPNSL2,JPIANG),MZA(JPNSL2,JPIANG)
      REAL AINMIN,AINMAX
      REAL ANGREF(JPREF), CAREF(JPREF), SAREF2(JPREF), CAREFI(JPREF)
C       
      COMMON /SGEOSEA/ RZV,RZW,RZVWSQ,
     .                 ANGGAM,ANGZEN,RWF,RCS2,MIA,DIA,MZA,DZA,
     .                 AINMIN,AINMAX,
     .                 ANGREF, CAREF, SAREF2, CAREFI
C       
C     AINMIN : Minimum incidence angle for the sea geometry (rad)
C     AINMAX : Maximum incidence angle for the sea geometry (rad)
C     ANGREF  :  incidence angle  (rad)
C     CAREF : cosinus of ANGREF
C     SAREF2 : sinus**2 of ANGREF
C     CAREFI: 1/(cosinus of ANGREF)
