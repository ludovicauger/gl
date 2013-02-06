#!/usr/bin/perl -w

use strict;
#
# Defined HARMONIE domains
#

my $default_ezone=11;
my $lnoextz=".FALSE.";

sub Harmonie_domains{
  my $domain=shift;

  my %domains = (
   'HMS_ALD_8'=>{
      'TSTEP'  => '300',                                 # Time step
      'NLON'   => '360',                                  # Number of points (x)
      'NLAT'   => '320',                                  # Number of points (y)
      'LONC'   => '16.9952715802594',
      'LATC'   => '46.1050864465158',
      'LON0'   => '17.0000000000000',
      'LAT0'   => '46.2447006400000',
      'GSIZE'  => '7963.36065555735',
   },
   'MUSC'=>{
      'TSTEP'  => '60',                                 # Time step
      'NLON'   => '4',                                  # Number of points (x)
      'NLAT'   => '1',                                  # Number of points (y)
      'LONC'   => '14.0',
      'LATC'   => '59.2',
      'LON0'   => '14.0',
      'LAT0'   => '59.2',
      'GSIZE'  => '2500.',                              # Grid size in meters (x,y)
      'EZONE'  => '0',
      'NMSMAX_LINE' => '1',
      'NSMAX_LINE' => '0',
   },
   'SWEDEN_2.5'=>{
      'TSTEP'  => '60',                                 # Time step
      'NLON'   => '450',                                # Number of points (x)
      'NLAT'   => '648',                                # Number of points (y)
      'LONC'   => '14.0',                               # Longitude of domain centre (degrees)
      'LATC'   => '62.3',                               # Latitude of domain center (degrees)
      'LON0'   => '11.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '65.0',                               # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                              # Grid size in meters (x,y)
      'BDNLON' => '480',                                # Number of points in intermediate area (x)
      'BDNLAT' => '675',                                # Number of points in intermediate area (y)
   },
   'TEST_11'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '50',                                # Number of points (x)
      'NLAT'   => '50',                                # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'BDNLON' => '80',                                # Number of points in intermediate area (x)
      'BDNLAT' => '80',                                # Number of points in intermediate area (y)
   },
   'TEST_1'=>{
      'TSTEP'  => '30',                                # Time step
      'NLON'   => '50',                                # Number of points (x)
      'NLAT'   => '50',                                # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '1000.',                             # Grid size in meters (x,y)
      'BDNLON' => '80',                                # Number of points in intermediate area (x)
      'BDNLAT' => '80',                                # Number of points in intermediate area (y)
   },
   'NORWAY_SOUTH_500'=>{
      'TSTEP'  => '30',                                # Time step
      'NLON'   => '500',                               # Number of points (x)
      'NLAT'   => '500',                               # Number of points (y)
      'LONC'   => '8.2',                               # Longitude of domain centre (degrees)
      'LATC'   => '60.1',                              # Latitude of domain center (degrees)
      'LON0'   => '-20.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '60.1',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '500.',                              # Grid size in meters (x,y)
   },
   'TEST_11_BIG'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '100',                               # Number of points (x)
      'NLAT'   => '100',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
   },
   'TEST_8'=>{
      'TSTEP'  => '200',                               # Time step
      'NLON'   => '50',                                # Number of points (x)
      'NLAT'   => '50',                                # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '8000.',                             # Grid size in meters (x,y)
      'BDNLON' => '80',                                # Number of points in intermediate area (x)
      'BDNLAT' => '80',                                # Number of points in intermediate area (y)
   },
   'IRELAND55'=>{
      'TSTEP'  => '120',                               # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '300',                               # Number of points (y)
      'LONC'   => '-8.5',                              # Longitude of domain centre (degrees)
      'LATC'   => '54.50',                             # Latitude of domain center (degrees)
      'GSIZE'  => '5500.',                             # Grid size in meters (x,y)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '53.5',                              # Reference latitude of the projection (degrees)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '320',                               # Number of points in intermediate area (y)
   },
   'IRELAND150'=>{
      'TSTEP'   => '360',                              # Time step
      'NLON'    => '50',                               # Number of points (x)
      'NLAT'    => '50',                               # Number of points (y)
      'LONC'    => '-8.5',                             # Longitude of domain centre (degrees)
      'LATC'    => '53.50',                            # Latitude of domain center (degrees)
      'GSIZE'   => '15000.',                           # Grid size in meters (x,y)
      'LON0'    => '0.0',                              # Reference longitude of the projection (degrees)
      'LAT0'    => '53.5',                             # Reference latitude of the projection (degrees)
      'BDNLON'  => '80',                               # Number of points in intermediate area (x)
      'BDNLAT'  => '80',                               # Number of points in intermediate area (y)
   },
   'IRELAND25'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '540',                               # Number of points (x)
      'NLAT'   => '500',                               # Number of points (y)
      'LONC'   => '-7.5',                              # Longitude of domain centre (degrees)
      'LATC'   => '53.50',                             # Latitude of domain center (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'LON0'   => '5.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '53.5',                              # Reference latitude of the projection (degrees)
      'BDNLON' => '600',                               # Number of points in intermediate area (x)
      'BDNLAT' => '540',                               # Number of points in intermediate area (y)
   },
   'NORWAY_POLAR'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '540',                               # Number of points (x)
      'NLAT'   => '450',                               # Number of points (y)
      'LONC'   => '-5.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '70.0',                              # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '90.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '16000.0',                           # Grid size in meters (x,y)
      'NMSMAX_LINE' => '269',
      'NSMAX_LINE'  => '224',
   },
   'RCR_POLAR'=>{
      'TSTEP'  => '360',                               # Time step
      'NLON'   => '648',                               # Number of points (x)
      'NLAT'   => '540',                               # Number of points (y)
      'LONC'   => '-10.0',                             # Longitude of domain centre (degrees)
      'LATC'   => '59.5',                              # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '90.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '16000.0',                           # Grid size in meters (x,y)
      'NMSMAX_LINE' => '323',
      'NSMAX_LINE'  => '269',
   },
   'AROME_2.5'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '800',                               # Number of points (x)
      'NLAT'   => '800',                               # Number of points (y)
      'LONC'   => '8.0',                               # Longitude of domain centre (degrees)
      'LATC'   => '58.0',                              # Latitude of domain center (degrees)
      'LON0'   => '8.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '58.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'NMSMAX_LINE' => '399',
      'NSMAX_LINE'  => '399',
      'BDNLON' => '900',                               # Number of points in intermediate area (x)
      'BDNLAT' => '900',                               # Number of points in intermediate area (y)
   },
   'TEST_2.5'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '50',                                # Number of points (x)
      'NLAT'   => '50',                                # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '80',                                # Number of points in intermediate area (x)
      'BDNLAT' => '80',                                # Number of points in intermediate area (y)
   },
   'SCANDINAVIA'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '256',                               # Number of points (x)
      'NLAT'   => '288',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'BDNLON' => '288',                               # Number of points in intermediate area (x)
      'BDNLAT' => '300',                               # Number of points in intermediate area (y)
   },
   'SCANWIDE'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '324',                               # Number of points (x)
      'NLAT'   => '360',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '59.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'EZONE'  => '63',                                # Number of points over extension zone
      'BDNLON' => '360',                               # Number of points in intermediate area (x)
      'BDNLAT' => '384',                               # Number of points in intermediate area (y)
   },
   'SCANDINAVIA_ROTM'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '256',                               # Number of points (x)
      'NLAT'   => '288',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '59.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '0.0',                               # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'BDNLON' => '288',                               # Number of points in intermediate area (x)
      'BDNLAT' => '300',                               # Number of points in intermediate area (y)
      'export LLMRT' => '.TRUE.',                      # Flag for rotated Mercator projection
   },
   'SCANDINAVIA_5.5'=>{
      'TSTEP'  => '120',                               # Time step
      'NLON'   => '540',                               # Number of points (x)
      'NLAT'   => '600',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '61.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '60.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '5500.',                             # Grid size in meters (x,y)
   },
   'SWEDEN_NORTH'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '288',                               # Number of points (x)
      'NLAT'   => '270',                               # Number of points (y)
      'LONC'   => '19.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '66.9',                              # Latitude of domain center (degrees)
      'LON0'   => '-13.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '67.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '300',                               # Number of points in intermediate area (x)
      'BDNLAT' => '288',                               # Number of points in intermediate area (y)
   },
   'SWEDEN_SOUTH'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '270',                               # Number of points (x)
      'NLAT'   => '288',                               # Number of points (y)
      'LONC'   => '15.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '58.0',                              # Latitude of domain center (degrees)
      'LON0'   => '15.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '58.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '288',                               # Number of points in intermediate area (x)
      'BDNLAT' => '300',                               # Number of points in intermediate area (y)
   },
   'SWEDEN_5.5'=>{
      'TSTEP'  => '120',                               # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '450',                               # Number of points (y)
      'LONC'   => '17.4',                              # Longitude of domain centre (degrees)
      'LATC'   => '61.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '60.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '5500.',                             # Grid size in meters (x,y)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '480',                               # Number of points in intermediate area (y)
   },
   'FINLAND_SOUTH'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '300',                               # Number of points (y)
      'LONC'   => '25.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '60.0',                              # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '60.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '320',                               # Number of points in intermediate area (y)
   },
   'FINLAND'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '600',                               # Number of points (y)
      'LONC'   => '25.5',                              # Longitude of domain centre (degrees)
      'LATC'   => '64.0',                              # Latitude of domain center (degrees)
      'LON0'   => '13.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '64.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '640',                               # Number of points in intermediate area (y)
   },
   'FRANCE_7.5'=>{
      'TSTEP'  => '180',                               # Time step
      'NLON'   => '400',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'LONC'   => '2.57831',                           # Longitude of domain centre (degrees)
      'LATC'   => '46.46885',                          # Latitude of domain center (degrees)
      'LON0'   => '2.57831',                           # Reference longitude of the projection (degrees)
      'LAT0'   => '46.46885',                          # Reference latitude of the projection (degrees)
      'GSIZE'  => '7500.',                             # Grid size in meters (x,y)
      'BDNLON' => '420',                               # Number of points in intermediate area (x)
      'BDNLAT' => '420',                               # Number of points in intermediate area (y)
   },
   'FRANCE_2.5'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '750',                               # Number of points (x)
      'NLAT'   => '720',                               # Number of points (y)
      'LONC'   => '2.0',                               # Longitude of domain centre (degrees)
      'LATC'   => '45.8',                              # Latitude of domain center (degrees)
      'LON0'   => '2.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '45.8',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '770',                               # Number of points in intermediate area (x)
      'BDNLAT' => '740',                               # Number of points in intermediate area (y)
   },
   'GLAMEPS_v0'=>{
      'TSTEP'  => '400',                               # Time step
      'NLON'   => '512',                               # Number of points (x)
      'NLAT'   => '432',                               # Number of points (y)
      'LONC'   => '-4.5',                              # Longitude of domain centre (degrees)
      'LATC'   => '52.3',                              # Latitude of domain center (degrees)
      'LON0'   => '35.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '45.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'BDNLON' => '288',                               # Number of points in intermediate area (x)
      'BDNLAT' => '300',                               # Number of points in intermediate area (y)
   },
   'NORWAY'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '270',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'LONC'   => '14.0',                              # Longitude of domain centre
      'LATC'   => '66.2',                              # Latitude of domain center
      'LON0'   => '-40.0',                             # Reference longitude of the
      'LAT0'   => '66.2',                              # Reference latitude of the
      'GSIZE'  => '11000.',
      'NSMAX_LINE'  => '199',
      'NMSMAX_LINE' => '134',
   },
   'NORWAY_2.5KM'=>{
      'TSTEP'  => '60',                                # Time step
       'NLON'  => '360',                               # Number of points (x)
       'NLAT'  => '800',                               # Number of points (y)
       'LONC'  => '14.2',                              # Longitude of domain centre (degrees)
       'LATC'  => '65.2',                              # Latitude of domain center (degrees)
       'LON0'  => '-23',                               # Reference longitude of the projection (degrees)
       'LAT0'  => '64.35',                             # Reference latitude of the projection (degrees)
       'GSIZE' => '2500.',                             # Grid size in meters (x,y)
       'BDNLON'=> '400',                               # Number of points in intermediate area (x)
       'BDNLAT'=> '864',                               # Number of points in intermediate area (y)
   },
   'NORWAY_4KM'=>{
      'TSTEP'  => '90',                                # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '500',                               # Number of points (y)
      'LONC'   => '16.40',                             # Longitude of domain centre (degrees)
      'LATC'   => '64.47',                             # Latitude of domain center (degrees)
      'LON0'   => '-23.',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '64.35',                             # Reference latitude of the projection (degrees)
      'GSIZE'  => '4000.',                             # Grid size in meters (x,y)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '540',                               # Number of points in intermediate area (y)
   },
   'NORWAY_5.5'=>{
      'TSTEP'  => '120',                               # Time step
      'NLON'   => '540',                               # Number of points (x)
      'NLAT'   => '810',                               # Number of points (y)
      'LONC'   => '13.0',                              # Longitude of domain centre
      'LATC'   => '66.0',                              # Latitude of domain center
      'LON0'   => '-40.0',                             # Reference longitude of the
      'LAT0'   => '68.0',                              # Reference latitude of the
      'GSIZE'  => '5500.',                             # Grid size in meters (x,y)
      'BDNLON' => '600',                               # Number of points in intermediate area (x)
      'BDNLAT' => '864',                               # Number of points in intermediate area (y)
   },
   'DENMARK'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '384',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'LONC'   => '9.9',                               # Longitude of domain centre (degrees)
      'LATC'   => '56.3',                              # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '56.3',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '400',                               # Number of points in intermediate area (x)
      'BDNLAT' => '432',                               # Number of points in intermediate area (y)
   },
   'DKCOEXP'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '648',                               # Number of points (x=>{
      'NLAT'   => '648',                               # Number of points (y=>{
      'LONC'   => '9.9',                               # Longitude of domain centre (degrees=>{
      'LATC'   => '56.3',                              # Latitude of domain center (degrees=>{
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees=>{
      'LAT0'   => '56.3',                              # Reference latitude of the projection (degrees=>{
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y=>{
      'BDNLON' => '675',                               # Number of points in intermediate area (x=>{
      'BDNLAT' => '675',                               # Number of points in intermediate area (y=>{
  },
  'DKA'=>{
      'TSTEP'  => '60',                                 # Time step
      'NLON'   => '800',                                # Number of points (x)
      'NLAT'   => '600',                                # Number of points (y)
      'LONC'   => '8.2',                                # Longitude of domain centre (degrees)
      'LATC'   => '56.7',                               # Latitude of domain center (degrees)
      'LON0'   => '25.0',                               # Reference longitude ofthe projection (degrees)
      'LAT0'   => '56.7',                               # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                              # Grid size in meters (x ,y)
      'BDNLON' => '864',                                # Number of points in intermediate area (x)
      'BDNLAT' => '640',                                # Number of points in in termediate area (y)
  },
   'GREENLAND'=>{
      'TSTEP'  => '150',                               # Time step
      'NLON'   => '576',                               # Number of points (x)
      'NLAT'   => '750',                               # Number of points (y)
      'LONC'   => '-40.0',                             # Longitude of domain centre (degrees)
      'LATC'   => '70.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-40.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '70.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '5000.',                             # Grid size in meters (x,y)
   },
   'NARSARSUAQ'=>{
      'TSTEP'  => '20',                                # Time step
      'NLON'   => '256',                               # Number of points (x)
      'NLAT'   => '256',                               # Number of points (y)
      'EZONE'  => '11',                                # Number of points over extension zone (x,y)
      'LONC'   => '-44.3',                             # Longitude of domain centre (degrees)
      'LATC'   => '60.2',                              # Latitude of domain center (degrees)
      'LON0'   => '-44.3',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '60.2',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2000.',                             # Grid size in meters (x,y)
      'BDNLON' => '288',                               # Number of points in intermediate area (x)
      'BDNLAT' => '288',                               # Number of points in intermediate area (y)
   },
   'NUUK'=>{
      'TSTEP'  => '30',                                # Time step
      'NLON'   => '200',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'EZONE'  => '11',                                # Number of points over extension zone (x,y)
      'LONC'   => '-47.8',                             # Longitude of domain centre (degrees)
      'LATC'   => '62.1',                              # Latitude of domain center (degrees)
      'LON0'   => '-10.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '61.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2000.',                             # Grid size in meters (x,y)
   },
   'H2500'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '1000',                              # Number of points (x)
      'NLAT'   => '750',                               # Number of points (y)
      'LONC'   => '8.0',                               # Longitude of domain centre (degrees)
      'LATC'   => '58.0',                              # Latitude of domain center (degrees)
      'LON0'   => '8.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '58.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
   },
   'ICELAND'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '240',                               # Number of points (y)
      'LONC'   => '-19.0',                             # Longitude of domain centre (degrees)
      'LATC'   => '64.7',                              # Latitude of domain center (degrees)
      'LON0'   => '-19.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '64.7',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '400',                               # Number of points in intermediate area (x)
      'BDNLAT' => '340',                               # Number of points in intermediate area (y)
   },
   'IBERIA'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '384',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'LONC'   => '-5.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '40.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-5.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '40.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '11000.',                            # Grid size in meters (x,y)
      'BDNLON' => '400',                               # Number of points in intermediate area (x)
      'BDNLAT' => '432',                               # Number of points in intermediate area (y)
   },
   'IBERIA_8'=>{
      'TSTEP'  => '300',                               # Time step
      'NLON'   => '486',                               # Number of points (x)
      'NLAT'   => '500',                               # Number of points (y)
      'LONC'   => '-5.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '40.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-5.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '40.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '8000.',                             # Grid size in meters (x,y)
      'BDNLON' => '512',                               # Number of points in intermediate area (x)
      'BDNLAT' => '540',                               # Number of points in intermediate area (y)
   },
   'IBERIA_2.5'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '576',                               # Number of points (x)
      'NLAT'   => '480',                               # Number of points (y)
      'LONC'   => '-2.5',                              # Longitude of domain centre (degrees)
      'LATC'   => '40.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-2.5',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '40.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '600',                               # Number of points in intermediatearea (x)
      'BDNLAT' => '576',                               # Number of points in intermediatearea (y)
   },
   'LACE'=>{
      'TSTEP'  => '400',                               # Time step
      'NLON'   => '320',                               # Number of points (x)
      'NLAT'   => '288',                               # Number of points (y)
      'LONC'   => '17.00',                             # Longitude of domain centre (degrees)
      'LATC'   => '46.2447006399999978',               # Latitude of domain center (degrees)
      'LON0'   => '17.00',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '46.2447006399999978',               # Reference latitude of the projection (degrees)
      'GSIZE'  => '9005.31309924004927',               # Grid size in meters (x,y)
   },
   'MEDITERRANEAN'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '300',                               # Number of points (x)
      'NLAT'   => '300',                               # Number of points (y)
      'LONC'   => '0.0',                               # Longitude of domain centre (degrees)
      'LATC'   => '40.0',                              # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '40.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '320',                               # Number of points in intermediate area (x)
      'BDNLAT' => '320',                               # Number of points in intermediate area (y)
   },
   'NETHERLANDS'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '800',                               # Number of points (x)
      'NLAT'   => '800',                               # Number of points (y)
      'LONC'   => '4.9',                               # Longitude of domain centre (degrees)
      'LATC'   => '51.967',                            # Latitude of domain center (degrees)
      'LON0'   => '0.0',                               # Reference longitude of the projection (degrees)
      'LAT0'   => '52.5',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '810',                               # Number of points in intermediate area (x)
      'BDNLAT' => '810',                               # Number of points in intermediate area (y)
   },
   'METCOOP25'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '540',                               # Number of points (x)
      'NLAT'   => '900',                               # Number of points (y)
      'LONC'   => '15.7',                              # Longitude of domain centre (degrees)
      'LATC'   => '64.0',                              # Latitude of domain center (degrees)
      'LON0'   => '-15.0',                             # Reference longitude of the projection (degrees)
      'LAT0'   => '64.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
   },
   'METCOOP25B'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '750',                               # Number of points (x)
      'NLAT'   => '960',                               # Number of points (y)
      'LONC'   => '15.0',                              # Longitude of domain centre (degrees)
      'LATC'   => '63.5',                              # Latitude of domain center (degrees)
      'LON0'   => '15.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '63.0',                              # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
   },
   'LITHUANIA'=>{
      'TSTEP'  => '60',                                # Time step
      'NLON'   => '384',                               # Number of points (x)
      'NLAT'   => '400',                               # Number of points (y)
      'LONC'   => '23.54',                             # Longitude of domain centre (degrees)
      'LATC'   => '55.19',                             # Latitude of domain center (degrees)
      'LON0'   => '14.0',                              # Reference longitude of the projection (degrees)
      'LAT0'   => '55.19',                             # Reference latitude of the projection (degrees)
      'GSIZE'  => '2500.',                             # Grid size in meters (x,y)
      'BDNLON' => '400',                               # Number of points in intermediate area (x)
      'BDNLAT' => '432',                               # Number of points in intermediate area (y)
   },
  );

  #
  # List available domains if the requested is not recognized
  #

  if ( ! exists $domains{$domain} ) {

    print "\nCould not find the definition of domain ".$domain." in Harmonie_domains.pm\n";
    print "Available domains are:\n\n";

    for my $key ( sort keys %domains ) {
       print "  $key\n";
    } ;
    exit 1 ;
  };

  # Check if all needed values are set and calclulate necessary ones
  foreach my $var ( ('TSTEP','NLON','NLAT','LONC','LATC','LON0','LAT0','GSIZE' )){
    unless ( $domains{$domain}{$var} ) { print "ERROR: $var is not set in Harmonie_domains.pm for domain $domain!\n"; exit 1;}
  };
  if ( $ENV{'BD_METHOD'} eq "old" ) {
    foreach my $var ( ('BDNLON','BDNLAT' )){
      unless ( $domains{$domain}{$var} ) { print "ERROR: $var is not set in Harmonie_domains.pm for domain $domain and is needed for BD_METHOD: ".$ENV{'BD_METHOD'}."\n"; exit 1;}
    };
  };

  # EZONE if not given by user
  unless ( $domains{$domain}{'EZONE'} ) { $domains{$domain}{'EZONE'}=$default_ezone; }

  # LNOEXTZ if not given by user
  unless ( $domains{$domain}{'LNOEXTZ'} ) { $domains{$domain}{'LNOEXTZ'}=$lnoextz; }

  # Set BDNLON and BDNLAT to 0 if not defined
  unless ( $domains{$domain}{'BDNLON'} ) { $domains{$domain}{'BDNLON'}=0; }
  unless ( $domains{$domain}{'BDNLAT'} ) { $domains{$domain}{'BDNLAT'}=0; }

  # Dimension of grid without extenzion zone
  my $NLON=$domains{$domain}{'NLON'};
  my $NLAT=$domains{$domain}{'NLAT'};
  my $EZONE=$domains{$domain}{'EZONE'};
  $domains{$domain}{'NDLUXG'}=$NLON - $EZONE ;
  $domains{$domain}{'NDGUXG'}=$NLAT - $EZONE ;

  # Sinus of LAT0
  my $pi = 3.14159265358979;
  my $LAT0=$domains{$domain}{'LAT0'};
  $domains{$domain}{'SINLAT0'}=sin($LAT0 * $pi/180. ) ;

  # Truncation of grid if not given by user
  unless ( $domains{$domain}{'NMSMAX_LINE'} ) { $domains{$domain}{'NMSMAX_LINE'}=floor(( $NLON -2 ) / 2) ; } ;
  unless ( $domains{$domain}{'NSMAX_LINE'} )  { $domains{$domain}{'NSMAX_LINE'}=floor(( $NLAT -2 ) / 2) ; } ;
  
  # Assign the return hash
  my %dom=();
  for my $att ( sort keys %{ $domains{$domain} } ) {
    $dom{$att}=$domains{$domain}{$att};
  };

  return %dom;
}
1;
