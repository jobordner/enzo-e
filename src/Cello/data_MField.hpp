// See LICENSE_CELLO file for license and copyright information

/// @file     data_MField.hpp
/// @author   James Bordner (jobordner@ucsd.edu)
/// @date     2026-12-16
/// @brief    [\ref Data] Declaration of the MField class

#ifndef DATA_MFIELD_HPP
#define DATA_MFIELD_HPP

class MField {

  /// @class    MField
  /// @ingroup  Data
  /// @brief    [\ref Data]

public: // interface

  /// Constructor
  MField() = default;

  /// Copy constructor
  MField(const MField & MField) = default;

  /// Move constructor
  MField(MField && MField) = default;

  /// Assignment operator
  MField & operator= (const MField & MField) = default;

  /// Move operator
  MField & operator= (MField && MField) = default;

  /// Destructor
  ~MField() = default;

  /// CHARM++ Pack / Unpack function
  void pup (PUP::er &p)
  {
    TRACEPUP;
    p | array_;
    p | modified_;
#ifdef CONFIG_USE_CUDA
    //    p | gpu_array_;
    p | gpu_modified_;
#endif
    p | mx_;
    p | my_;
    p | mz_;
    p | gx_;
    p | gy_;
    p | gz_;
  }

  void set_modified (bool modified = true)
  { modified_ = modified; }
  void set_cpu_modified (bool modified = true)
  { modified_ = modified; }

  bool is_modified() const { return modified_; }
  bool is_cpu_modified() const { return modified_; }

#ifdef CONFIG_USE_CUDA
  void set_gpu_modified (bool gpu_modified = true)
  { gpu_modified_ = gpu_modified; }
  bool is_gpu_modified() const { return gpu_modified_; }

  void gpu_to_cpu ();
  void cpu_to_gpu();
#endif

  std::vector<cello_float> & array()
  {
    modified_ = true;
    return array_;
  }
  const std::vector<cello_float> & array() const
  {
    return array_;
  }

  void set_attributes(int mx, int my, int mz,
                      int gx, int gy, int gz)
  {
    mx_ = mx; my_ = my; mz_ = mz;
    gx_ = gx; gy_ = gy; gz_ = gz;
  }

  void attributes(int * mx, int * my, int * mz,
                  int * gx, int * gy, int * gz) const
  {
    *mx = mx_; *my = my_; *mz = mz_;
    *gx = gx_; *gy = gy_; *gz = gz_;
  }

  void scale (double scaling)
  {
    for (auto & x : array_) x *= scaling;
    scaling_ *= scaling;
  }
  void unscale ()
  {
    double scale = 1.0 / scaling_;
    for (auto & x : array_) x *= scale;
    scaling_ = 1.0;
  }

  double scaling () const { return scaling_; }

  cello_float * data () { return array_.data();  }

  int data_size () const
  {
    int size = 0;

    SIZE_VECTOR_TYPE(size,cello_float,array_);

    return size;

  };
  char * save_data (char * buffer) const
  {
    char * pc = buffer;
    SAVE_VECTOR_TYPE(pc,cello_float,array_);
    ASSERT2 ("MField::save_data()",
             "Expecting buffer size %d actual size %d",
             MField::data_size(),(pc-buffer),
             (MField::data_size() == (pc-buffer)));
  }
  char * load_data (char * buffer)
  {
    char * pc = buffer;
    LOAD_VECTOR_TYPE(pc,cello_float,array_);
  }

private: // attributes

  // NOTE: change pup() method whenever attributes change

  /// Array of values defining the mesh field (on the CPU)
  std::vector<cello_float> array_;
  bool modified_;

#ifdef CONFIG_USE_CUDA
  /// Array of values defining the mesh field on the GPU
  cello_float * gpu_array_;
  bool gpu_modified_;
#endif

  int mx_,my_,mz_;
  int gx_,gy_,gz_;

  double scaling_;
  double time_;
};

#endif /* DATA_MFIELD_HPP */

