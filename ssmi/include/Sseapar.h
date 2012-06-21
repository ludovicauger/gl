C     /SEAPAR/     
C     31/05/95
C     28/07/98 Revised for vectorization (E.Gerard)
C
      INTEGER JPFVECX
      PARAMETER (JPFVECX=511)
      REAL PEMSL(JPNSL2,JPCHPF,JPFVECX)
      INTEGER NINCI(JPPF,JPFVECX)
C     PEMSL : Slope emissivity
C     NINCI : index of incidence to use in geosea table
      COMMON /SSEAPAR/ PEMSL,NINCI

