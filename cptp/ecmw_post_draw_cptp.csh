#!/bin/csh -f
#PBS -l nodes=1:ppn=1
#PBS -l walltime=0:15:00
#PBS -N CPTP
#PBS -q normal@cirrus1
#PBS -j eo
##PBS -W block=true

   source  ~/jobs/OPER/UTIL/ENVI/POST/ecmw_src
#  source /opt/modules/default/init/tcsh
#  module unload ncarg
#  module load ncarg/6.2.1
   source /usr/share/Modules/init/csh
   module purge
   module load gcc ncl/6.1.2 libfabric imagemagick/7.1.0-5

#  cp /op/nwp/post/MODL/GDPS/N128/LOGO/anal.tim $ECMWLOGO
   setenv ANLTIM `cat $ECMWLOGO/anal.tim |cut -c1-10`

### SOURCE FORTRAN PROGRAM
   set SOURCE = ecmw_post_draw_cptp

   if ( ! -e $ECMWDABA/$SOURCE.so ) then
    cd $ECMW_SRC
    WRAPIT $SOURCE.stub $SOURCE.f90
    mv ./$SOURCE.so $ECMWDABA
   endif

   foreach tim ( 000 003 006 009 012 015 018 021 024 027 030 033 036 039 042 \
                     045 048 051 054 057 060 063 066 069 072 075 078 081 084 \
                     090 096 108 120 132 144 )
   setenv fff $tim

#  setenv fff $1  : if split,

   setenv ECMWDABA $ECMWDABA
   setenv ECMWGIFD $ECMWGIFD

   cd $ECMWDABA
   $NCARG_ROOT/bin/ncl $SOURCE.ncl &
   sleep 1

   end   #foreach
   wait  #waiting to finish background jobs
#
