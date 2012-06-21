  SUBROUTINE DISTX(rrlat,rrlon,plat,plon,dist,znar)

  IMPLICIT NONE

  REAL, PARAMETER :: conv_rad = 0.017453292
  REAL, PARAMETER :: R = 6371.0
  REAL, PARAMETER :: PI = 3.14159
  REAL, PARAMETER :: H = 35800.0

  REAL, INTENT(IN)  :: rrlat, rrlon, plat, plon
  REAL, INTENT(OUT) :: dist, znar

  REAL :: rlat, rlon, rplat, rplon, crlat, crlon, srlat, srlon, cplat, cplon, splat, splon
  REAL :: xx, yy, zz, arcl, rang, s

  rlat = rrlat*conv_rad
  rlon = rrlon*conv_rad
  rplat = plat*conv_rad
  rplon = plon*conv_rad

  crlat = COS(rlat)
  crlon = COS(rlon)
  srlat = SIN(rlat)
  srlon = SIN(rlon)
  cplat = COS(rplat)
  cplon = COS(rplon)
  splat = SIN(rplat)
  splon = SIN(rplon)

  xx = cplat*cplon - crlat*crlon
  yy = cplat*splon - crlat*srlon
  zz = splat - srlat                                                    

  dist = SQRT(xx*xx + yy*yy + zz*zz)
  arcl = 2.0*ASIN(dist/2.0)
  dist = arcl*R
  rang = 360.0*dist/(2.0*PI*R)

  s = SQRT(R*R + (R+H)*(R+H) - 2.0*R*(R+H)*cos(rang*conv_rad))

  znar = ASIN(R*SIN(rang*conv_rad)/s)/conv_rad

  RETURN                                                            
  END SUBROUTINE DISTX        
