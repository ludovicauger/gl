REAL FUNCTION RELHUM(PQ,PT,PP)

REAL, INTENT(IN)   :: PQ, PT, PP

!  Calculate relative humidity in percentage from q, T and pressure.
!  We use pressure of water vapour at saturation
!  based on the WMO definition of saturation, i.e. always
!  with respect to water. This is in agreement with the 
!  reporting practive from radiosondes

RKBOL=1.380658E-23
RNAVO=6.0221367E+23

R=RNAVO*RKBOL

RMD=28.9644
RMV=18.0153

RD=1000.*R/RMD
RV=1000.*R/RMV

R2ES=611.21
R3LES=17.502
R4LES=32.19

RTT=273.16
 
ZEPS=RD/RV

ZESAT= R2ES*EXP(R3LES*(PT-RTT)/(PT-R4LES))

ZQS=ZEPS*ZESAT/(PP-(1.-ZEPS)*ZESAT)

RELHUM = 100. * PQ / ZQS

END
