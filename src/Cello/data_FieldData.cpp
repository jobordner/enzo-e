// See LICENSE_CELLO file for license and copyright information

/// @file     data_FieldData.cpp
/// @author   James Bordner (jobordner@ucsd.edu)
/// @date     Wed May 19 18:17:50 PDT 2010
/// @brief    Implementation of the FieldData class

#include "cello.hpp"
#include "data.hpp"

#include "pngwriter.h"

//----------------------------------------------------------------------

FieldData::FieldData
(
 const FieldDescr * field_descr,
 int nx, int ny, int nz
 ) throw()
  :
#ifdef CONFIG_USE_MFIELDS
  mfields_(),
#else
  array_permanent_(),
  array_permanent_modified_(),
#endif
  array_temporary_(),
  array_temporary_modified_(),
#ifdef CONFIG_USE_GPU
  gpu_index_(0),
  gpu_array_permanent_()
  gpu_array_permanent_modified_()
  gpu_array_temporary_()
  gpu_array_temporary_modified_()
#endif
  coarse_dimensions_(),
  array_coarse_(),
  ghosts_allocated_(true),
  history_id_(),
  history_time_(),
  units_scaling_(),
  owns_array_(true),
  coalesced_array_(false)
{
  if (nx != 0) {
    size_[0] = nx;
    size_[1] = ny;
    size_[2] = nz;
  } else {
    size_[0] = 0;
    size_[1] = 0;
    size_[2] = 0;
  }

  // Initialize history temporary fields

  if (field_descr) set_history_(field_descr);

}

//----------------------------------------------------------------------

FieldData::~FieldData() throw()
{
}

//----------------------------------------------------------------------

void FieldData::pup(PUP::er &p)
{
  TRACEPUP;

  PUParray(p,size_,3);
#ifdef CONFIG_USE_MFIELDS
  p | mfields_;
#else
  p | array_permanent_;
#endif
  p | array_temporary_;

#ifdef CONFIG_USE_GPU
  p | gpu_index_;
  p | gpu_array_permanent_;
  p | gpu_array_temporary_;
  p | gpu_array_permanent_modified_;
  p | gpu_array_temporary_modified_;
#endif

  p | coarse_dimensions_;
  p | array_coarse_;

  p | ghosts_allocated_;
  p | history_id_;
  p | history_time_;
  p | units_scaling_;
  p | owns_array_;
  p | coalesced_array_;

}


//----------------------------------------------------------------------

int FieldData::dimensions
(const FieldDescr * field_descr, int id_field,
 int * pmx, int * pmy, int * pmz ) const throw()
{
  int nx,ny,nz;
  int gx,gy,gz;
  int cx,cy,cz;
  size      (&nx,&ny,&nz);
  field_descr->ghost_depth (id_field,&gx,&gy,&gz);
  field_descr->centering (id_field,&cx,&cy,&cz);

  const int mx = (nx > 1) ? (nx + 2*gx + cx) : 1;
  const int my = (ny > 1) ? (ny + 2*gy + cy) : 1;
  const int mz = (nz > 1) ? (nz + 2*gz + cz) : 1;

  // Return axis sizes

  if (pmx) (*pmx) = mx;
  if (pmy) (*pmy) = my;
  if (pmz) (*pmz) = mz;

  // Return total size

  return mx*my*mz;
}

//----------------------------------------------------------------------

int FieldData::size( int * nx, int * ny, int * nz ) const throw()
{
  if (nx) (*nx) = size_[0];
  if (ny) (*ny) = size_[1];
  if (nz) (*nz) = size_[2];
  return size_[0]*size_[1]*size_[2];
}

//----------------------------------------------------------------------

const cello_float * FieldData::values
( const FieldDescr * field_descr,
  int id_field, int index_history ) const throw ()
{
  return (const cello_float *)
    ((FieldData *)this) -> values(field_descr,id_field, index_history);
}

//----------------------------------------------------------------------

cello_float * FieldData::values
(const FieldDescr * field_descr,
 int id_field, int index_history ) throw ()
{
  cello_float * values = nullptr;

  if (id_field >= 0) {

    if (field_descr->is_permanent(id_field)) {
      const int ih = index_history;
      const int nh = field_descr->num_history();
      ASSERT2("FieldData::values()",
            "index_history %d must be between 0 and %d",
            ih,nh,
            (0 <= ih && ih <= nh));
      const int np = field_descr->num_permanent();
      id_field = history_id_[id_field + np*ih];
    }

    if (field_descr->is_permanent(id_field)) {

      const int num_fields = field_descr->field_count();
      if (0 <= id_field && id_field < num_fields) {
#ifdef CONFIG_USE_MFIELDS
        values = mfields_[id_field].data();
#else
        values = array_permanent_[id_field].data();
#endif
      }

    } else {

      // temporary field

      int id_temp = id_field - field_descr->num_permanent();

      if (0 <= id_temp && id_temp < int(array_temporary_.size())) {
        if (array_temporary_[id_temp].size() > 0) {
          values = array_temporary_[id_temp].data();
        }
      }
    }
  }
  return values;
}

//----------------------------------------------------------------------

template <class T>
std::shared_ptr<T[]> FieldData::values_at (const FieldDescr * field_descr,
                                           std::string name, double time)
{ return values_at<T> (field_descr,field_descr->field_id(name),time); }

template std::shared_ptr<double[]>
FieldData::values_at<double> (const FieldDescr * , std::string, double);
template std::shared_ptr<float[]>
FieldData::values_at<float> (const FieldDescr * , std::string, double);

//----------------------------------------------------------------------

template <class T>
std::shared_ptr<T[]> FieldData::values_at (const FieldDescr * field_descr,
                                           int id_field, double time)
{
  const int nh = history_time_.size();

  // Verify that either (time == current) or history available
  ASSERT2("FieldData::values_at(field_descr,id_field,time)",
          "Cannot interpolate: no field history available for time %g "
          "(available time %g)",
          time, history_time_[0],
          ((time == history_time_[0]) || (nh >= 2)));

  for (int ih=0; ih<nh; ih++) {

    if (time == history_time_[ih]) {
      // field at given time available? return (but don't delete!)
      std::shared_ptr<T[]> ptr((T*)values(field_descr,id_field,ih),
                             [](auto p){ /* no-op deleter */ });
      return ptr;

    } else if ((history_time_[ih] < time) ||
              (ih == nh-1) ) {

      // field between time[ih-1] < time < time[ih] or
      // or extrapolate before oldest?
      int mx,my,mz;
      dimensions(field_descr,id_field,&mx,&my,&mz);
      std::shared_ptr<T[]> v (new T[mx*my*mz]);
      int i0=std::max(0,ih-1);
      int i1=std::max(1,ih);
      T * v0 = (T*)values(field_descr,id_field,i0);
      T * v1 = (T*)values(field_descr,id_field,i1);
      T a0 = (time              - history_time_[i1])
        /    (history_time_[i0] - history_time_[i1]); 
      T a1 = (history_time_[i0] - time)
        /    (history_time_[i0] - history_time_[i1]); 
      for (int iz=0; iz<mz; iz++) {
        for (int iy=0; iy<my; iy++) {
          for (int ix=0; ix<mx; ix++) {
            int i = ix+mx*(iy+my*iz);
            v[i] = a0*v0[i] + a1*v1[i];
          }
        }
      }
      return v;
    }
  }
  return nullptr;
}

template std::shared_ptr<double[]>
FieldData::values_at<double> (const FieldDescr *, int, double);
template std::shared_ptr<float[]>
FieldData::values_at<float> (const FieldDescr *, int, double);

//----------------------------------------------------------------------

const cello_float * FieldData::coarse_values
( const FieldDescr * field_descr,
  int id_field, int index_history ) const throw ()
{
  return (const cello_float *)
    ((FieldData *)this) -> coarse_values(field_descr,id_field, index_history);
}

//----------------------------------------------------------------------

cello_float * FieldData::coarse_values
(const FieldDescr * field_descr,
 int id_field, int index_history ) throw ()
{
  ASSERT("FieldData::coarse_values", "index_history must be 0",
         index_history == 0);
  return array_coarse_[id_field].data();
}

//----------------------------------------------------------------------

const cello_float * FieldData::unknowns
( const FieldDescr * field_descr,
  int id_field, int index_history ) const throw ()
{
  return (const cello_float *)
    ((FieldData *)this) -> unknowns(field_descr,id_field,index_history);
}

//----------------------------------------------------------------------

cello_float * FieldData::unknowns
(const FieldDescr * field_descr,
 int id_field, int index_history  ) throw ()
{

  cello_float * unknowns = values(field_descr,id_field,index_history);

  // Then adjust for ghost zones
  if ( ghosts_allocated() && unknowns ) {

    int gx,gy,gz;
    int mx,my;

    field_descr->ghost_depth    (id_field,&gx,&gy,&gz);
    dimensions(field_descr,id_field,&mx,&my);

    unknowns += (gx + mx*(gy + my*gz));
  }
  return unknowns;
}

//----------------------------------------------------------------------

void FieldData::cell_width
(
 double xm, double xp, double * hx,
 double ym, double yp, double * hy,
 double zm, double zp, double * hz
 ) const throw ()
{
  if (hx) (*hx) = (xp-xm) / size_[0];
  if (hy) (*hy) = (yp-ym) / size_[1];
  if (hz) (*hz) = (zp-zm) / size_[2];
}

//----------------------------------------------------------------------

void FieldData::clear
(
 const FieldDescr * field_descr,
 float              value,
 int                id_field_first,
 int                id_field_last) throw()
{
  // Handle default parameters
  if (id_field_first == -1) {
    id_field_first = 0;
    id_field_last  = field_descr->field_count() - 1;
  } else if (id_field_last == -1) {
    id_field_last  = id_field_first;
  }
  // Clear fields
  for (int id_field = id_field_first;
       id_field <= id_field_last;
       id_field++) {
    const int m = dimensions (field_descr,id_field);
#ifdef CONFIG_USE_MFIELDS
    cello_float * array = mfields_[id_field].data();
#else
    cello_float * array = array_permanent_[id_field].data();
#endif
    std::fill_n(array,m,value);
  }
}

//----------------------------------------------------------------------

void FieldData::copy
(
 const FieldDescr * field_descr,
 int id_src,
 int id_dst,
 bool l_ghost) throw()
{
  int mx,my,mz;
  int gx,gy,gz;
  const int m = dimensions(field_descr,id_src,&mx,&my,&mz);
  field_descr->ghost_depth(id_src,&gx,&gy,&gz);
#ifdef CONFIG_USE_MFIELDS
  cello_float * src  = mfields_[id_src].data();
  cello_float * dst  = mfields_[id_dst].data();
#else
  cello_float * src  = array_permanent_[id_src].data();
  cello_float * dst  = array_permanent_[id_dst].data();
#endif
  if (l_ghost) {
    for (int i=0; i<m; i++) {
      dst[i] = src[i];
    }
  } else {
    for (int iz=gz; iz<mz-gz; iz++) {
      for (int iy=gy; iy<my-gy; iy++) {
        for (int ix=gx; ix<mx-gx; ix++) {
          const int i = ix + mx*(iy + my*iz);
          dst[i] = src[i];
        }
      }
    }
  }
}

//----------------------------------------------------------------------

void FieldData::allocate_permanent
(const FieldDescr * field_descr,
 bool ghosts_allocated,
 bool coalesced_array,
 bool owns_data) throw()
{
  // Error check size

  ASSERT ("FieldData::allocate_permanent",
          "Allocate called with zero field size",
          (size_[0] > 0 && size_[1] > 0 && size_[2] > 0));

  allocate_coarse(field_descr);

  ghosts_allocated_ = ghosts_allocated;

  // Allocate permanent fields
  const int np = field_descr->num_permanent();
#ifdef CONFIG_USE_MFIELDS
  mfields_.resize(np);
#else
  array_permanent_.resize(np);
#endif
  for (int ip=0; ip<np; ip++) {
    const int m = dimensions(field_descr,ip);
#ifdef CONFIG_USE_MFIELDS
    mfields_[ip].array().resize(m);
#else
    array_permanent_[ip].resize(m);
#endif
  }

  // Allocate any "temporary" fields for history
  const int nh = field_descr->num_history();
  for (int ih=0; ih<nh; ih++) {
    for (int ip=0; ip<np; ip++) {
      const int i = ip + np*(ih+1);
      allocate_temporary (field_descr,history_id_[i]);
    }
  }
}

//----------------------------------------------------------------------

void FieldData::allocate_temporary (const FieldDescr * field_descr,
                                    int id_field) throw ()

{
  allocate_coarse(field_descr,id_field);

  int index_field = id_field - field_descr->num_permanent();
  if (! (index_field < int(array_temporary_.size()))) {
    array_temporary_.resize(index_field+1);
  }

  if (array_temporary_[index_field].size() == 0) {
    const int m = dimensions(field_descr,id_field);
    array_temporary_[index_field].resize(m);
  }
}

//----------------------------------------------------------------------

#ifdef CONFIG_USE_CUDA

//----------------------------------------------------------------------

void FieldData::gpu_allocate_permanent
(const FieldDescr * field_descr) throw()
{

  // Error check size
  ASSERT ("FieldData::gpu_allocate_permanent",
          "Allocate called with zero field size",
          (size_[0] > 0 && size_[1] > 0 && size_[2] > 0));

  // Allocate all permanent fields
  const int np = field_descr->num_permanent();
  gpu_array_permanent_.resize(np);
  for (int ip=0; ip<np; ip++) {
    const int m = dimensions(field_descr,ip);
    ERROR ("FieldData::gpu_allocate_permanent",
           "Not implemeted yet");
    gpu_array_permanent_[ip] =
      cello::cuda::allocate_array (m);
  }

  // Allocate any "temporary" fields for history
  const int nh = field_descr->num_history();
  for (int ih=0; ih<nh; ih++) {
    for (int ip=0; ip<np; ip++) {
      const int i = ip + np*(ih+1);
      gpu_allocate_temporary (field_descr,history_id_[i]);
    }
  }
}

//----------------------------------------------------------------------

void FieldData::gpu_allocate_temporary (const FieldDescr * field_descr,
                                    int id_field) throw ()

{
  allocate_coarse(field_descr,id_field);

  int index_field = id_field - field_descr->num_permanent();
  if (! (index_field < int(array_temporary_.size()))) {
    array_temporary_.resize(index_field+1);
  }

  if (array_temporary_[index_field].size() == 0) {
    const int m = dimensions(field_descr,id_field);
    array_temporary_[index_field].resize(m);
  }
}

//----------------------------------------------------------------------

#endif /* CONFIG_USE_CUDA */

//----------------------------------------------------------------------

void FieldData::allocate_coarse (const FieldDescr * field_descr) throw ()

{
  const int num_fields = field_descr->field_count();

  if (! (num_fields < int(array_coarse_.size()))) {
      array_coarse_.resize(num_fields);
      coarse_dimensions_. resize(num_fields);
  }

  for (int id_field=0; id_field<num_fields; id_field++) {
    allocate_coarse(field_descr,id_field);
  }
}

//----------------------------------------------------------------------

void FieldData::allocate_coarse (const FieldDescr * field_descr, int id_field) throw ()

{
  if (! ((id_field+1) < int(array_coarse_.size()))) {
      array_coarse_.resize((id_field+1));
      coarse_dimensions_. resize((id_field+1));
  }

  if (array_coarse_[id_field].size() == 0) {
    int mx,my,mz;
    const int m = coarse_dimensions(field_descr,id_field,&mx,&my,&mz);

    array_coarse_[id_field].resize(m);
    coarse_dimensions_[id_field] = m;
    cello_float * array = array_coarse_[id_field].data();
    std::fill_n(array,m,0.0);

  }
}

//----------------------------------------------------------------------

void FieldData::deallocate_temporary (const FieldDescr * field_descr) throw()
{
  for (size_t index_field=0; index_field<array_temporary_.size(); index_field++) {
    deallocate_temporary(field_descr,index_field);
  }
  array_temporary_.clear();
}

//----------------------------------------------------------------------

void FieldData::deallocate_temporary (const FieldDescr * field_descr,
                                      int id_field) throw()
{
  int index_field = id_field - field_descr->num_permanent();
  if (index_field < (int)array_temporary_.size()) {
    array_temporary_[index_field].clear();
  }
}

//----------------------------------------------------------------------

void FieldData::deallocate_coarse () throw()
{
  for (size_t index_field=0; index_field<array_coarse_.size(); index_field++) {
    deallocate_coarse(index_field);
  }
  array_coarse_.clear();
}

//----------------------------------------------------------------------

void FieldData::deallocate_coarse (int index_field) throw()
{
  if (index_field < (int)array_coarse_.size()) {
    array_coarse_[index_field].clear();
    coarse_dimensions_ [index_field] = 0;
  }
}
//----------------------------------------------------------------------

void FieldData::deallocate_permanent () throw()
{
  if (owns_array_) {
#ifdef CONFIG_USE_MFIELDS
    mfields_.clear();
#else
    for (int ip=0; ip<array_permanent_.size(); ip++) {
      array_permanent_[ip].clear();
    }
    array_permanent_.clear();
#endif
  }
}

//----------------------------------------------------------------------

int FieldData::coarse_dimensions
(
 const FieldDescr * field_descr,
 int                id_field,
 int              * mcx,
 int              * mcy,
 int              * mcz
 ) const throw()
{
  // Determine augmented coarse block size

  int nx,ny,nz;
  int gx,gy,gz;
  int cx,cy,cz;
  size (&nx,&ny,&nz);
  field_descr->ghost_depth (id_field,&gx,&gy,&gz);
  field_descr->centering   (id_field,&cx,&cy,&cz);

  const int mx = std::max(nx, nx/2 + gx+(gx%2) + cx + 2);
  const int my = std::max(ny, ny/2 + gy+(gy%2) + cy + 2);
  const int mz = std::max(nz, nz/2 + gz+(gz%2) + cz + 2);

  if (mcx) (*mcx) = mx;
  if (mcy) (*mcy) = my;
  if (mcz) (*mcz) = mz;

  return mx*my*mz;
}

//----------------------------------------------------------------------

void FieldData::png (const FieldDescr * field_descr,
                     const std::string & file_name,
                     int id_field,
                     int NX, int NY,
                     bool include_ghost,
                     double min, double max)
{
  int mx,my,mz;
  dimensions(field_descr,id_field,&mx,&my,&mz);
  int gx,gy,gz;
  field_descr->ghost_depth (id_field,&gx,&gy,&gz);

  if (include_ghost) { gx=gy=gz=0; }

  cello_float * x = values(field_descr,id_field);

  // Determine the range of values to determine field image colors
  if (max <= min) {
    min=1e37;
    max=-1e37;
    for (int iz=gz; iz<mz-gz; iz++) {
      for (int iy=gy; iy<my-gy; iy++) {
        for (int ix=gx; ix<mx-gx; ix++) {
          int i = ix+mx*(iy+my*iz);
          min=std::min(cello_float(min),x[i]);
          max=std::max(cello_float(max),x[i]);
        }
      }
    }
  }
  CkPrintf ("Writing %s field %s range [%g %g]\n",
            file_name.c_str(),field_descr->field_name(id_field).c_str(),min,max);

  if (max <= min) max = min + 1;
  
  // Open the PNG file
  pngwriter * plot = new pngwriter (NX,NY,0,file_name.c_str());

  // Write Field data
  const int nx = mx-2*gx;
  const int ny = my-2*gy;
  int ix_min=10000,ix_max=-100000;
  int iy_min=10000,iy_max=-100000;
  double c_min=1e10, c_max=-1e10;
  for (int iz=gz; iz<mz-gz; iz++) {
    for (int iy=gy; iy<my-gy; iy++) {
      const int iym = (iy - gy)*NY / ny;
      const int iyp = (iy - gy + 1)*NY / ny - 1;
      iy_min = std::min(iy_min,iym);
      iy_min = std::min(iy_min,iyp);
      iy_max = std::max(iy_max,iym);
      iy_max = std::max(iy_max,iyp);
      for (int ix=gx; ix<mx-gx; ix++) {
        const int ixm = (ix - gx)*NX / nx;
        const int ixp = (ix - gx + 1)*NX / nx - 1;
        ix_min = std::min(ix_min,ixm);
        ix_min = std::min(ix_min,ixp);
        ix_max = std::max(ix_max,ixm);
        ix_max = std::max(ix_max,iyp);
        const int i = ix+mx*(iy+my*iz);
        double c = (x[i]-min) / (max-min);
        plot->filledsquare(ixm,iym, ixp,iyp, c, c, c);
        c_min=std::min(c,c_min);
        c_max=std::max(c,c_max);
      }
    }
  }
  CkPrintf ("Image pixel range [ %d:%d , %d:%d] = %g:%g\n",
            ix_min,ix_max,iy_min,iy_max,c_min,c_max);

  // Close the PNG file
  plot->close();
  delete plot;
}

//----------------------------------------------------------------------

void FieldData::save_history (const FieldDescr * field_descr, double time)
{
  // Cycle temporary field id's, and copy permanent to history_id_[0]

  const int np = field_descr->num_permanent();
  const int nh = field_descr->num_history();

  if (nh > 0) {

    // Save oldest history id's

    std::vector<int> history_id_save;
    history_id_save.resize(np);
    for (int ip=0; ip<np; ip++) {
      history_id_save[ip] = history_id_[ip+np*nh];
    }

    // Shuffle remaining id's
    for (int ih=nh; ih>1; ih--) {
      for (int ip=0; ip<np; ip++) {
        history_id_[ip+np*(ih)] = history_id_[ip+np*(ih-1)];
      }
    }

    // Copy saved oldest id's to newest id's

    for (int ip=0; ip<np; ip++) {
      history_id_[ip+np] = history_id_save[ip];
    }

    // Copy field values to newest history
    for (int ip=0; ip<np; ip++) {
      cello_float * src = values(field_descr,ip,0);
      cello_float * dst = values(field_descr,ip,1);
      const int size = dimensions(field_descr,ip);
      memcpy (dst,src,size*sizeof(cello_float));
    }

    // Shuffle times and save newest time

    for (int ih=nh; ih>0; ih--) {
      history_time_[ih] = history_time_[ih-1];
    }

    history_time_[0] = time;
  }
}

//----------------------------------------------------------------------

void FieldData::units_scale_cgs
(const FieldDescr * field_descr, int id, double amount)
{
  // Return if scaling by 1.0
  if (amount == 1.0) return;

  // Allocate units scaling for this field if not allocated
  units_allocate_(id);

  // Return if already scaled by amount
  if (units_scaling_[id] == amount) return;

  // Error if scaling by 0.0
  ASSERT1("FieldData::units_scale_cgs()",
          "Trying to scale field %d by 0.0",
          id, (amount != 0.0));

  // Unscale first if already scaled
  if (units_scaling_[id] != 1.0) {
    units_scale_code (field_descr,id, units_scaling_[id]);
  }

  // Scale by "amount"
  const int m = dimensions(field_descr,id);
  cello_float * array = values(field_descr,id);
  for (int i=0; i<m; i++) array[i] *= amount;
  // update units_scaling_ to indicate it's scaled by amount
  units_scaling_[id] = amount;
}

//----------------------------------------------------------------------

void FieldData::units_scale_code (const FieldDescr * field_descr, int id, double amount)
{
 // Allocate units scaling for this field if not allocated
  units_allocate_(id);

  if (units_scaling_[id] != 1.0) {
    // scale by "scale" = 1.0 / [current scaling]
    double scale = 1.0 / amount;
    if (units_scaling_[id] != amount) {
      WARNING3("FieldData::units_scale_code()",
               "new scaling factor %g differs from old scaling factor %g for field %d\n",
               amount,units_scaling_[id],id);
    }
    const int m = dimensions(field_descr,id);
    cello_float * array = values(field_descr,id);
    for (int i=0; i<m; i++) array[i] *= scale;

    units_scaling_[id] = 1.0;
  }
}

//----------------------------------------------------------------------

int FieldData::data_size (FieldDescr * field_descr) const
{

  int size = 0;

  SIZE_ARRAY_TYPE(size,int,size_,3);
#ifdef CONFIG_USE_MFIELDS
  SIZE_VECTOR_OBJECT_TYPE(size,MField,mfields_);
#else
  SIZE_VECTOR_TYPE(size,cello_float,array_permanent_);
#endif
  SIZE_VECTOR_VECTOR_TYPE(size,cello_float,array_temporary_);
  SIZE_SCALAR_TYPE(size,bool,ghosts_allocated_);
  SIZE_VECTOR_TYPE(size,int,history_id_);
  SIZE_VECTOR_TYPE(size,double,history_time_);
  SIZE_VECTOR_TYPE(size,double,units_scaling_);
  SIZE_SCALAR_TYPE(size,bool,owns_array_);
  SIZE_SCALAR_TYPE(size,bool,coalesced_array_);
  SIZE_VECTOR_TYPE(size,int,coarse_dimensions_);
  SIZE_VECTOR_VECTOR_TYPE(size,cello_float,array_coarse_);

  return size;
}

//----------------------------------------------------------------------

char * FieldData::save_data (FieldDescr * field_descr,
                                char * buffer) const
{
  char * pc = buffer;

  SAVE_ARRAY_TYPE(pc,int,size_,3);
#ifdef CONFIG_USE_MFIELDS
  SAVE_VECTOR_OBJECT_TYPE(pc,MField,mfields_);
#else
  SAVE_VECTOR_TYPE(pc,cello_float,array_permanent_);
#endif
  SAVE_VECTOR_VECTOR_TYPE(pc,cello_float,array_temporary_);
  SAVE_SCALAR_TYPE(pc,bool,ghosts_allocated_);
  SAVE_VECTOR_TYPE(pc,int,history_id_);
  SAVE_VECTOR_TYPE(pc,double,history_time_);
  SAVE_VECTOR_TYPE(pc,double,units_scaling_);
  SAVE_SCALAR_TYPE(pc,bool,owns_array_);
  SAVE_SCALAR_TYPE(pc,bool,coalesced_array_);
  SAVE_VECTOR_TYPE(pc,int,coarse_dimensions_);
  SAVE_VECTOR_VECTOR_TYPE(pc,cello_float,array_coarse_);

  ASSERT2("FieldData::save_data()",
          "Buffer has size %ld but expecting size %d",
          (pc-buffer),data_size(field_descr),
          ((pc-buffer) == data_size(field_descr)));

  return pc;
}

//----------------------------------------------------------------------

char * FieldData::load_data (FieldDescr * field_descr,
                             char * buffer)
{
  char * pc = buffer;

  LOAD_ARRAY_TYPE(pc,int,size_,3);
#ifdef CONFIG_USE_MFIELDS
  LOAD_VECTOR_OBJECT_TYPE(pc,MField,mfields_);
#else
  LOAD_VECTOR_TYPE(pc,cello_float,array_permanent_);
#endif
  LOAD_VECTOR_VECTOR_TYPE(pc,cello_float,array_temporary_);
  LOAD_SCALAR_TYPE(pc,bool,ghosts_allocated_);
  LOAD_VECTOR_TYPE(pc,int,history_id_);
  LOAD_VECTOR_TYPE(pc,double,history_time_);
  LOAD_VECTOR_TYPE(pc,double,units_scaling_);
  LOAD_SCALAR_TYPE(pc,bool,owns_array_);
  LOAD_SCALAR_TYPE(pc,bool,coalesced_array_);
  LOAD_VECTOR_TYPE(pc,int,coarse_dimensions_);
  LOAD_VECTOR_VECTOR_TYPE(pc,cello_float,array_coarse_);

  ASSERT2("FieldData::load_data()",
          "Buffer has size %ld but expecting size %d",
          (pc-buffer),data_size(field_descr),
          ((pc-buffer) == data_size(field_descr)));

  return pc;
}

//----------------------------------------------------------------------

FieldMsg * FieldData::pack_field_msg_
(FieldDescr * field_descr,
 int index_field, int refresh_type, int level,
 int index_prolong, int index_restrict,  int ic3[3])
{
  // Initialize if3[] and ig3[]
  int  if3[3] = {0,0,0};
  int g3[3];
  cello::field_descr()->ghost_depth(index_field,g3,g3+1,g3+2);
  if (refresh_type != +1)
    for (int i=0; i<3; i++) g3[i]=0;

  // Create Refresh object
  Refresh * refresh = new Refresh;
  refresh->add_field(index_field);
  refresh->set_prolong(index_prolong);
  refresh->set_restrict(index_restrict);

  // Create FieldFace object
  FieldFace field_face 
    (level, refresh_type, if3, ic3, g3, refresh);

  Field field (cello::field_descr(), this);

  // Create FieldMsg with copied data and return
  const int n = field_face.num_elements_array(field);
  FieldMsg * msg  = new (n) FieldMsg;

  field_face.face_to_array(field,msg->a);

  msg->ic3[0] = ic3[0];
  msg->ic3[1] = ic3[1];
  msg->ic3[2] = ic3[2];

  return msg;

}

//----------------------------------------------------------------------

void FieldData::unpack_field_msg_
(FieldDescr * field_descr,
 FieldMsg * msg, int index_field, int refresh_type, int level,
 int index_prolong, int index_restrict)
{
  // Initialize if3[] and ig3[]
  int if3[3] = {0,0,0};
  int g3[3] = {0,0,0};
  if (refresh_type == +1) {
    field_descr->ghost_depth(index_field,g3,g3+1,g3+2);
  }

  // Create Refresh object
  Refresh * refresh = new Refresh;
  refresh->add_field(index_field);
  refresh->set_prolong(index_prolong);
  refresh->set_restrict(index_restrict);

  // Create FieldFace object to copy packed msg data into field
  int * ic3 = msg->ic3;
  FieldFace field_face
    (level,refresh_type, if3, ic3, g3, refresh, true);

  Field field ( field_descr, this);
  field_face.array_to_face(msg->a, field);

  delete msg;
}

//======================================================================

void FieldData::set_history_(const FieldDescr * field_descr)
{
  const int np = field_descr->num_permanent();
  const int nh = field_descr->num_history();

  history_id_.  resize(np*(nh+1));
  history_time_.resize(nh+1);
  for (int ih=0; ih<=nh; ih++) {
    for (int ip=0; ip<np; ip++) {
      int i = ip + np*ih;
      history_id_[i] = (ih==0) ? ip : field_descr->history_id(ip,ih);
    }
    history_time_[ih] = 0.0;
  }
}

//----------------------------------------------------------------------

template<class T>
CelloView<T, 3> FieldData::make_view_
(const FieldDescr * field_descr,
 int id_field, ghost_choice choice,
 int index_history,  bool coarse) throw()
{
  // get the pointer
  cello_float* ptr;
  int mx, my, mz; // store the shape of the field
  if (coarse) {

    ASSERT("FieldData::make_view_",
           "ghost_choice::include is required to load coarse field data",
           choice == ghost_choice::include);
    ptr = this->coarse_values(field_descr, id_field, index_history);
    this->coarse_dimensions(field_descr, id_field, &mx, &my, &mz);

  } else {

    // get the pointer and determine if ghost zones are included
    bool includes_ghost;
    switch (choice){
    case ghost_choice::permit:
      ptr = this->values(field_descr, id_field, index_history);
      includes_ghost = this->ghosts_allocated();
      break;
    case ghost_choice::include:
      ptr = this->values(field_descr, id_field, index_history);
      ASSERT("FieldData::make_view_",
             ("ghost zones must be allocated when ghost_choice::include is "
              "specified and loading non-coarse data"),
             this->ghosts_allocated());
      includes_ghost = true;
      break;
    case ghost_choice::exclude:
      ptr = this->unknowns(field_descr, id_field, index_history);
      includes_ghost = false;
      break;
    default:
      ERROR("FieldData::make_view_",
            "Encountered unhandled ghost_choice value");
    }

    // determine the shape of the output (including ghost zones)
    this->dimensions(field_descr,id_field,&mx,&my,&mz);

    if (!includes_ghost){ // subtract ghost depth from the shape
      int gx, gy, gz;
      field_descr->ghost_depth(id_field,&gx,&gy,&gz);

      mx = (mx > 1) ? (mx - 2*gx) : mx;
      my = (my > 1) ? (my - 2*gy) : my;
      mz = (mz > 1) ? (mz - 2*gz) : mz;
    }
  }

  if (ptr == nullptr){
    const char* field_type = (coarse) ? "coarse field" : "field";
    ERROR2("data_view_", "There is no %s with id %d", field_type, id_field);
    // alternatively, we could just return CelloView<T,3>()
  }

  return CelloView<T, 3>(reinterpret_cast<T*>(ptr), mz, my, mx);
}

template CelloView<float, 3> FieldData::make_view_
(const FieldDescr * field_descr,
 int id_field, ghost_choice choice,
 int index_history, bool coarse) throw();
template CelloView<double, 3> FieldData::make_view_
(const FieldDescr * field_descr,
 int id_field, ghost_choice choice,
 int index_history, bool coarse) throw();

template CelloView<long double, 3> FieldData::make_view_
(const FieldDescr * field_descr,
 int id_field, ghost_choice choice,
 int index_history, bool coarse) throw();
