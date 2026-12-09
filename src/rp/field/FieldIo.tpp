#ifndef RP_FIELD_IO_TPP
#define RP_FIELD_IO_TPP

/*
* PSCF - Polymer Self-Consistent Field
*
* Copyright 2015 - 2026, David Morse (morse012@um.edu) and co-authors
* Distributed under the terms of the GNU General Public License.
*/

#include "FieldIo.h"

#include <pscf/fieldIo/fieldCheck.h>
#include <pscf/fieldIo/rFieldIo.h>
#include <pscf/crystal/shiftToMinimum.h>
#include <pscf/crystal/UnitCell.h>
#include <pscf/crystal/Basis.h>
#include <pscf/crystal/SpaceGroup.h>
#include <pscf/crystal/UnitCell.h>
#include <pscf/crystal/BFieldComparison.h>
#include <pscf/field/FFT.h>
#include <pscf/field/RFieldComparison.h>
#include <pscf/field/RField.h>
#include <pscf/fieldIo/rFieldIo.h>
#include <pscf/fieldIo/fieldCheck.h>

#include <pscf/backend/HostRecvArray.h>
#include <pscf/backend/HostSendArray.h>
#include <pscf/backend/VecOp.h>
#include <pscf/backend/complex.h>
#include <pscf/mesh/Mesh.h>
#include <pscf/mesh/MeshIterator.h>
#include <pscf/mesh/MeshIteratorFortran.h>
#include <pscf/math/IntVec.h>

#include <util/containers/DArray.h>
#include <util/containers/DMatrix.h>
#include <util/misc/FileMaster.h>
#include <util/misc/Log.h>
#include <util/format/Str.h>
#include <util/format/Int.h>
#include <util/format/Dbl.h>

#include <iomanip>
#include <string>

namespace Pscf {
namespace Rp {

   using namespace Util;

   /*
   * Constructor.
   */
   template <int D, class T>
   FieldIo<D,T>::FieldIo()
    : meshPtr_(nullptr),
      fftPtr_(nullptr),
      hasGroupPtr_(nullptr),
      groupNamePtr_(nullptr),
      groupPtr_(nullptr),
      basisPtr_(nullptr),
      fileMasterPtr_(nullptr),
      nMonomer_(0),
      isAllocatedBasis_(false),
      isAllocatedRGrid_(false),
      isAllocatedKGrid_(false)
   {}

   // Default destructor

   // Initialization functions

   /*
   * Create associations with other members of a parent Domain<D> object.
   */
   template <int D, class T>
   void FieldIo<D,T>::associate(
                    Mesh<D> const & mesh,
                    FFT<D,T> const & fft,
                    typename UnitCell<D>::LatticeSystem const & lattice,
                    bool const & hasGroup,
                    std::string const & groupName,
                    SpaceGroup<D> const & group,
                    Basis<D> & basis)
   {
      meshPtr_ = &mesh;
      fftPtr_ = &fft;
      latticePtr_ = &lattice;
      hasGroupPtr_ = &hasGroup;
      groupNamePtr_ = &groupName;
      groupPtr_ = &group;
      basisPtr_ = &basis;
   }

   /*
   * Create an association with a FileMaster.
   */
   template <int D, class T>
   void FieldIo<D,T>::setFileMaster(FileMaster const & fileMaster)
   {  fileMasterPtr_ = &fileMaster; }

   /*
   * Set nMonomer, the number of monomer types.
   */
   template <int D, class T>
   void FieldIo<D,T>::setNMonomer(int nMonomer)
   {
      // Preconditions - require that function is only called once
      UTIL_CHECK(nMonomer_ == 0);
      UTIL_CHECK(nMonomer > 0);

      nMonomer_ = nMonomer; 
   }

   // Field File IO - Symmetry-Adapted Basis Format

   /*
   * Read an array of fields in basis format from an input stream.
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldsBasis(
                              std::istream& in,
                              DArray< DArray<double> >& fields,
                              UnitCell<D>& unitCell) const
   {
      // Precondition
      UTIL_CHECK(hasGroup());

      // Read header (checks compatibility with space group)
      int nMonomer;
      bool isSymmetric;
      readFieldHeader(in, nMonomer, unitCell, isSymmetric);
      UTIL_CHECK(isSymmetric);
      UTIL_CHECK(basis().isInitialized());
      // Note: readFieldHeader can initialize basis if not done previously
      int nBasisIn = readNBasis(in);

      // Check allocation of fields container
      if (fields.isAllocated()) {
         int nMonomerFields, fieldCapacity;
         inspectArrays(fields, nMonomerFields, fieldCapacity);
         UTIL_CHECK(nMonomerFields == nMonomer);
         UTIL_CHECK(fieldCapacity == basis().nBasis());
      } else {
         fields.allocate(nMonomer);
         for (int i = 0; i < nMonomer; ++i) {
            fields[i].allocate(basis().nBasis());
         }
      }

      // Read field data (components in basis)
      Pscf::readBasisData(in, fields, unitCell, mesh(), basis(), nBasisIn);
   }

   /*
   * Open-close a file and read a set of fields in basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldsBasis(
                              std::string filename,
                              DArray<DArray<double> >& fields,
                              UnitCell<D>& unitCell) const
   {

      std::ifstream file;
      fileMaster().openInputFile(filename, file);
      readFieldsBasis(file, fields, unitCell);
      file.close();
   }

   /*
   * Read a single field in basis format from an input stream
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldBasis(
                              std::istream& in,
                              DArray<double>& field,
                              UnitCell<D>& unitCell) const
   {
      // Local array of fields, of type required by readFieldsBasis
      DArray< DArray<double> > fields;

      // If single field is allocated, allocate local array fields
      if (field.isAllocated()) {
         int capacity = field.capacity();
         UTIL_CHECK(basis().nBasis() == capacity);
         fields.allocate(1);
         fields[0].allocate(capacity);
      }
      // Otherwise, pass unallocated fields array to readFieldsBasis,
      // which will allocate it as necessary.

      // Read file containing a single field
      readFieldsBasis(in, fields, unitCell);

      // Check that only one field was read from file
      UTIL_CHECK(fields.capacity() == 1);

      // Copy data from local array fields to function parameter field.
      // The assignment operator will allocate the field if necessary.
      field = fields[0];
   }

   /*
   * Open-close a file and read a single field in basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldBasis(
                              std::string filename,
                              DArray<double>& field,
                              UnitCell<D>& unitCell) const
   {
      std::ifstream file;
      fileMaster().openInputFile(filename, file);
      readFieldBasis(file, field, unitCell);
      file.close();
   }

   /*
   * Write an array of fields in basis format to an output stream.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsBasis(
                              std::ostream &out,
                              DArray< DArray<double> > const & fields,
                              UnitCell<D> const & unitCell) const
   {
      // Inspect fields to obtain nMonomer and fieldCapacity
      int nMonomer;
      int fieldCapacity;
      inspectArrays(fields, nMonomer, fieldCapacity);

      // Preconditions
      UTIL_CHECK(basis().isInitialized());
      UTIL_CHECK(fieldCapacity <= basis().nBasis());
      int nBasis = fieldCapacity;

      // Write header
      bool isSymmetric = true;
      writeFieldHeader(out, nMonomer, unitCell, isSymmetric);
      writeNBasis(out, nBasis);

      // Write data (field components)
      Pscf::writeBasisData(out, fields, basis());
   }

   /*
   * Open-close a file, and write an array of fields in basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsBasis(
                              std::string filename,
                              DArray<DArray<double> > const & fields,
                              UnitCell<D> const & unitCell) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      writeFieldsBasis(file, fields, unitCell);
      file.close();
   }

   /*
   * Write a single field in basis format to an output stream.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldBasis(
                              std::ostream& out,
                              DArray<double> const & field,
                              UnitCell<D> const & unitCell) const
   {
      // Create local array of type required by writeFieldsBasis
      DArray<DArray<double> > fields;
      fields.allocate(1);
      fields[0].allocate(field.capacity());

      // Copy data from input parameter to local array
      fields[0] = field;

      writeFieldsBasis(out, fields, unitCell);
   }

   /*
   * Open-close a file, and write a single field in basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldBasis(
                              std::string filename,
                              DArray<double> const & field,
                              UnitCell<D> const & unitCell) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      writeFieldBasis(file, field, unitCell);
      file.close();
   }

   // Field IO in r-grid format

   /*
   * Read an array of fields in r-grid format.
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldsRGrid(
                              std::istream &in,
                              DArray< RField<D,T> >& fields,
                              UnitCell<D>& unitCell) const
   {
      // Read header and check fields dimensions
      int nMonomer;
      bool isSymmetric;
      readFieldHeader(in, nMonomer, unitCell, isSymmetric);
      readMeshDimensions(in, mesh().dimensions());
      checkAllocateFields(fields, nMonomer, mesh().dimensions());

      // Setup local host arrays
      DArray< HostSendArray<RealT,T> > hostFields;
      associateArrays(hostFields, fields);

      // Read data
      Pscf::readRGridData(in, hostFields, nMonomer, mesh().dimensions());

      // Copy host -> device 
      copyArrays(fields, hostFields);
      //dissociateArrays(hostFields);

      // Return true iff the header contains a space group declaration
      return isSymmetric;
   }

   /*
   * Open-close a file, and write an array of fields in r-grid format
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldsRGrid(
                              std::string filename,
                              DArray< RField<D,T> >& fields,
                              UnitCell<D>& unitCell) const
   {
      std::ifstream file;
      fileMaster().openInputFile(filename, file);
      bool isSymmetric;
      isSymmetric = readFieldsRGrid(file, fields, unitCell);
      file.close();
      return isSymmetric;
   }

   /*
   * Read the data section of an array of fields in r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldsRGridData(
                              std::istream& in,
                              DArray< RField<D,T> >& fields,
                              int nMonomer) const
   {
      // Precondition: Check dimensions of fields
      checkAllocateFields(fields, nMonomer, mesh().dimensions());

      // Setup local host arrays
      DArray< HostSendArray<RealT,T> > hostFields;
      associateArrays(hostFields, fields);

      // Read data section of file
      Pscf::readRGridData(in, hostFields, nMonomer, mesh().dimensions());

      // Copy host -> device 
      copyArrays(fields, hostFields);
      //dissociateArrays(hostFields);
   }

   /*
   * Read a single field in r-grid format.
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldRGrid(
                              std::istream &in,
                              RField<D,T> & field,
                              UnitCell<D>& unitCell) const
   {

      // Read header and check field dimensions
      int nMonomer;
      bool isSymmetric;
      readFieldHeader(in, nMonomer, unitCell, isSymmetric);
      UTIL_CHECK(nMonomer == 1);
      readMeshDimensions(in, mesh().dimensions());
      checkAllocateField(field, mesh().dimensions());

      // Setup local host array
      HostSendArray<RealT,T> hostField;
      hostField.associate(field);

      // Read data section with one field
      Pscf::readRGridData(in, hostField, mesh().dimensions());

      // Copy from host to device 
      field = hostField;
      //hostField.dissociate();

      // Return true iff the header contains a space group declaration
      return isSymmetric;
   }

   /*
   * Open-close a file, and read a single field in r-grid format
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldRGrid(
                              std::string filename,
                              RField<D,T> & field,
                              UnitCell<D>& unitCell) const
   {
      std::ifstream file;
      fileMaster().openInputFile(filename, file);
      bool isSymmetric;
      isSymmetric = readFieldRGrid(file, field, unitCell);
      file.close();
      return isSymmetric;
   }

   /*
   * Write an array of fields in r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsRGrid(
                              std::ostream &out,
                              DArray< RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              bool writeHeader,
                              bool isSymmetric,
                              bool writeMeshSize) const
   {
      // Inspect fields array, check field dimensions
      int nMonomer;
      IntVec<D> meshDimensions;
      inspectFields(fields, nMonomer, meshDimensions);
      UTIL_CHECK(meshDimensions == mesh().dimensions());
      int meshSize = mesh().size();
      UTIL_CHECK(fields[0].capacity() == meshSize);

      // Write header
      if (writeHeader){
         writeFieldHeader(out, nMonomer, unitCell, isSymmetric);
      }
      if (writeMeshSize){
         writeMeshDimensions(out, meshDimensions);
      }

      // Copy field data to host container
      DArray< HostRecvArray<RealT,T> > hostFields;
      copyArrays(hostFields, fields);

      // Write data section
      Pscf::writeRGridData(out, hostFields, nMonomer, meshDimensions);

      dissociateArrays(hostFields);
   }

   /*
   * Open-close a file, and write an array of fields in r-grid format
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsRGrid(
                              std::string filename,
                              DArray< RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              bool isSymmetric) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      bool writeHeader = true;
      bool writeMeshSize = true;
      writeFieldsRGrid(file, fields, unitCell,
                       writeHeader, isSymmetric, writeMeshSize);
      file.close();
   }

   /*
   * Write a single field in r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldRGrid(
                              std::ostream &out,
                              RField<D,T> const & field,
                              UnitCell<D> const & unitCell,
                              bool writeHeader,
                              bool isSymmetric) const
   {
      IntVec<D> meshDimensions = field.meshDimensions();
      int meshSize = field.capacity();
      UTIL_CHECK(meshDimensions == mesh().dimensions());
      UTIL_CHECK(meshSize == mesh().size());

      // Write header
      if (writeHeader) {
         writeFieldHeader(out, 1, unitCell, isSymmetric);
         writeMeshDimensions(out, meshDimensions);
      }

      // Copy field data to host container
      HostRecvArray<RealT,T> hostField;
      hostField = field;

      // Write data from hostField
      Pscf::writeRGridData(out, hostField, meshDimensions);

      hostField.dissociate();
   }

   /*
   * Open-close a file, and write a single field in r-grid format
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldRGrid(
                              std::string filename,
                              RField<D,T> const & field,
                              UnitCell<D> const & unitCell,
                              bool isSymmetric) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      bool writeHeader = true;
      writeFieldRGrid(file, field, unitCell, writeHeader, isSymmetric);
      file.close();
   }

   // Field IO in k-grid format

   /*
   * Read an array of fields in k-grid format
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldsKGrid(
                              std::istream &in,
                              DArray< RFieldDft<D,T> >& fields,
                              UnitCell<D>& unitCell) const
   {
      // Read header and validate field mesh dimensions
      int nMonomer;
      bool isSymmetric;
      readFieldHeader(in, nMonomer, unitCell, isSymmetric);
      readMeshDimensions(in, mesh().dimensions());
      checkAllocateFields(fields, nMonomer, mesh().dimensions());
      IntVec<D> dftDimensions = fields[0].dftDimensions();

      // Allocate hostFields
      DArray< HostSendArray<ComplexT,T> > hostFields;
      associateArrays(hostFields, fields);

      // Read data into hostFields
      Pscf::readKGridData(in, hostFields, nMonomer, dftDimensions);

      // Copy host to device
      copyArrays(fields, hostFields);
      //dissociateArrays(hostFields);

      // Return true iff the header contains a space group declaration
      return isSymmetric;
   }

   /*
   * Open-close a file, and read an array of fields in k-grid format
   */
   template <int D, class T>
   bool FieldIo<D,T>::readFieldsKGrid(
                              std::string filename,
                              DArray< RFieldDft<D,T> >& fields,
                              UnitCell<D>& unitCell) const
   {
      std::ifstream file;
      fileMaster().openInputFile(filename, file);
      bool isSymmetric;
      isSymmetric = readFieldsKGrid(file, fields, unitCell);
      file.close();
      return isSymmetric;
   }

   /*
   * Write an array of fields in k-grid format
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsKGrid(
                              std::ostream &out,
                              DArray< RFieldDft<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              bool isSymmetric) const
   {
      // Read header and validate field mesh dimensions
      int nMonomer;
      IntVec<D> meshDimensions;
      inspectFields(fields, nMonomer, meshDimensions);
      UTIL_CHECK(mesh().dimensions() == meshDimensions);
      IntVec<D> dftDimensions = fields[0].dftDimensions();

      // Write header
      writeFieldHeader(out, nMonomer, unitCell, isSymmetric);
      writeMeshDimensions(out, meshDimensions);

      // Copy data from device to host container
      DArray< HostRecvArray<ComplexT,T> > hostFields;
      copyArrays(hostFields, fields);

      // Write data from host container
      Pscf::writeKGridData(out, hostFields, nMonomer, dftDimensions);

      dissociateArrays(hostFields);
   }

   /*
   * Open-close a file, and write an array of fields in k-grid format
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldsKGrid(
                              std::string filename,
                              DArray< RFieldDft<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              bool isSymmetric) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      writeFieldsKGrid(file, fields, unitCell, isSymmetric);
      file.close();
   }

   // Field Format Conversion Functions - Basis <-> KGrid

   /*
   * Convert a single field from basis to k-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToKGrid(
                              DArray<double> const & in,
                              RFieldDft<D,T>& out) const
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(out.isAllocated());
      UTIL_CHECK(in.capacity() > 0);
      UTIL_CHECK(out.meshDimensions() == mesh().dimensions());

      // Setup host container for k-grid data
      HostSendArray<ComplexT,T> hostField;
      hostField.associate(out);

      // Convert basis to k-grid on host
      Pscf::convertBasisToKGrid(in, hostField, basis(),
                                out.dftDimensions());

      // Copy from host to device
      out = hostField;
      //hostField.dissociate();
   }

   /*
   * Convert array of fields from basis to k-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToKGrid(
                              DArray< DArray <double> > const & in,
                              DArray< RFieldDft<D,T> >& out) const
   {
      // Inspect input and output field containers
      int nMonomer, nMonomerOut, capacity;
      inspectArrays(in, nMonomer, capacity);
      IntVec<D> dimensions;
      inspectFields(out, nMonomerOut, dimensions);
      UTIL_CHECK(nMonomer == nMonomerOut);
      UTIL_CHECK(capacity == basis().nBasis());
      UTIL_CHECK(dimensions == mesh().dimensions());

      // Convert fields for all monomer types
      for (int i = 0; i < nMonomer; ++i) {
         convertBasisToKGrid(in[i], out[i]);
      }
   }

   /*
   * Convert a field file from basis to k-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToKGrid(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateKGrid();
      checkAllocateBasis(inFileName);
      UnitCell<D> tmpUnitCell;
      readFieldsBasis(inFileName, tmpFieldsBasis_, tmpUnitCell);
      convertBasisToKGrid(tmpFieldsBasis_, tmpFieldsKGrid_);
      writeFieldsKGrid(outFileName, tmpFieldsKGrid_, tmpUnitCell);
   }

   /*
   * Write a single field from k-grid to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToBasis(
                              RFieldDft<D,T> const & in,
                              DArray<double>& out,
                              bool checkSymmetry,
                              double epsilon) const
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(out.isAllocated());
      UTIL_CHECK(in.meshDimensions() == mesh().dimensions());
      UTIL_CHECK(out.capacity() > 0);

      // Copy k-grid data from device to const host container
      HostRecvArray<ComplexT,T> hostField;
      hostField = in;

      // Convert from k-grid to basis format on host
      Pscf::convertKGridToBasis(hostField, out, basis(),
                                in.dftDimensions(),
                                checkSymmetry, epsilon);

      hostField.dissociate();
   }

   /*
   * Convert array of fields from k-grid format to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToBasis(
                              DArray< RFieldDft<D,T> > const & in,
                              DArray< DArray <double> > & out,
                              bool checkSymmetry,
                              double epsilon) const
   {
      // Inspect input and output containers
      int nMonomer, nMonomerOut, capacity;
      IntVec<D> dimensions;
      inspectFields(in, nMonomer, dimensions);
      inspectArrays(out, nMonomerOut, capacity);
      UTIL_CHECK(nMonomer == nMonomerOut);

      // Convert fields for all monomer types
      for (int i = 0; i < nMonomer; ++i) {
         convertKGridToBasis(in[i], out[i], checkSymmetry, epsilon);
      }
   }

   /*
   * Convert a field file from k-grid to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToBasis(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateKGrid();
      checkAllocateBasis(inFileName);
      UnitCell<D> tmpUnitCell;
      readFieldsKGrid(inFileName, tmpFieldsKGrid_, tmpUnitCell);
      convertKGridToBasis(tmpFieldsKGrid_, tmpFieldsBasis_);
      writeFieldsBasis(outFileName, tmpFieldsBasis_, tmpUnitCell);
   }

   // Field Format Conversion Functions - Basis <-> RGrid

   /*
   * Convert a single field from basis to r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToRGrid(
                              DArray<double> const & in,
                              RField<D,T>& out) const
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(out.isAllocated());
      checkAllocateField(workDft_, mesh().dimensions());
      convertBasisToKGrid(in, workDft_);
      fft().inverseTransformUnsafe(workDft_, out);
   }

   /*
   * Convert an array of fields from basis to r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToRGrid(
                              DArray< DArray <double> > const & in,
                              DArray< RField<D,T> >& out) const
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(out.isAllocated());
      UTIL_CHECK(in.capacity() == out.capacity());
      checkAllocateField(workDft_, mesh().dimensions());

      int n = in.capacity();
      for (int i = 0; i < n; ++i) {
         convertBasisToKGrid(in[i], workDft_);
         fft().inverseTransformUnsafe(workDft_, out[i]);
      }
   }

   /*
   * Convert a field file from basis to r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertBasisToRGrid(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateRGrid();
      checkAllocateBasis(inFileName);
      UnitCell<D> tmpUnitCell;

      readFieldsBasis(inFileName, tmpFieldsBasis_, tmpUnitCell);
      convertBasisToRGrid(tmpFieldsBasis_, tmpFieldsRGrid_);
      writeFieldsRGrid(outFileName, tmpFieldsRGrid_, tmpUnitCell);
   }

   /*
   * Convert a single field from r-grid to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToBasis(
                              RField<D,T> const & in,
                              DArray<double> & out,
                              bool checkSymmetry,
                              double epsilon) const
   {
      checkAllocateField(workDft_, mesh().dimensions());
      fft().forwardTransform(in, workDft_);
      convertKGridToBasis(workDft_, out, checkSymmetry, epsilon);
   }

   /*
   * Convert an array of fields from r-grid to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToBasis(
                              DArray< RField<D,T> > const & in,
                              DArray< DArray <double> > & out,
                              bool checkSymmetry,
                              double epsilon) const
   {
      // Inspect input and output containers
      int nMonomer, nMonomerOut, capacity;
      IntVec<D> dimensions;
      inspectFields(in, nMonomer, dimensions);
      UTIL_CHECK(mesh().dimensions() == dimensions);
      inspectArrays(out, nMonomerOut, capacity);
      UTIL_CHECK(nMonomer == nMonomerOut);
      checkAllocateField(workDft_, dimensions);

      // Convert RGrid -> KGrid -> Basis for each field
      for (int i = 0; i < nMonomer; ++i) {
         fft().forwardTransform(in[i], workDft_);
         convertKGridToBasis(workDft_, out[i], checkSymmetry, epsilon);
      }
   }

   /*
   * Convert a field file from r-grid to basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToBasis(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateRGrid();
      checkAllocateBasis(inFileName);
      UnitCell<D> tmpUnitCell;
      readFieldsRGrid(inFileName, tmpFieldsRGrid_, tmpUnitCell);
      convertRGridToBasis(tmpFieldsRGrid_, tmpFieldsBasis_);
      writeFieldsBasis(outFileName, tmpFieldsBasis_, tmpUnitCell);
   }

   // FFT conversion functions (KGrid <-> RGrid) [Same in Rpc and Rpg]

   /*
   * Apply inverse FFT to an array of k-grid fields, converting to r-grid.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToRGrid(
                              DArray< RFieldDft<D,T> > const & in,
                              DArray< RField<D,T> >& out) const
   {
      UTIL_ASSERT(in.capacity() == out.capacity());
      int n = in.capacity();
      for (int i = 0; i < n; ++i) {
         fft().inverseTransformSafe(in[i], out[i]);
      }
   }

   /*
   * Apply inverse FFT to a single k-grid field, converting to r-grid.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToRGrid(
                            RFieldDft<D,T> const & in, 
                            RField<D,T>& out) 
   const
   {
      fft().inverseTransformSafe(in, out);
   }

   /*
   * Apply forward FFT to an array of r-grid fields, converting to k-grid.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToKGrid(
                              DArray< RField<D,T> > const & in,
                              DArray< RFieldDft<D,T> >& out) const
   {
      UTIL_ASSERT(in.capacity() == out.capacity());
      int n = in.capacity();
      for (int i = 0; i < n; ++i) {
         fft().forwardTransform(in[i], out[i]);
      }
   }

   /*
   * Apply forward FFT to a single r-grid field, converting to k-grid.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToKGrid(
                              RField<D,T> const & in,
                              RFieldDft<D,T>& out) const
   {  fft().forwardTransform(in, out); }

   /*
   * Convert a field file from k-grid to r-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertKGridToRGrid(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateKGrid();
      checkAllocateRGrid();
      UnitCell<D> tmpUnitCell;
      bool isSymmetric;
      isSymmetric = readFieldsKGrid(inFileName, tmpFieldsKGrid_,
                                    tmpUnitCell);
      for (int i = 0; i < nMonomer_; ++i) {
         fft().inverseTransformUnsafe(tmpFieldsKGrid_[i],
                                      tmpFieldsRGrid_[i]);
      }
      // Declare the group only if the input file and the system have one
      writeFieldsRGrid(outFileName, tmpFieldsRGrid_, tmpUnitCell,
                       isSymmetric && hasGroup());
   }

   /*
   * Convert a field file from r-grid to k-grid format.
   */
   template <int D, class T>
   void FieldIo<D,T>::convertRGridToKGrid(
                                std::string const & inFileName,
                                std::string const & outFileName) const
   {
      checkAllocateRGrid();
      checkAllocateKGrid();
      UnitCell<D> tmpUnitCell;
      bool isSymmetric;
      isSymmetric = readFieldsRGrid(inFileName, tmpFieldsRGrid_,
                                    tmpUnitCell);
      convertRGridToKGrid(tmpFieldsRGrid_, tmpFieldsKGrid_);
      // Declare the group only if the input file and the system have one
      writeFieldsKGrid(outFileName, tmpFieldsKGrid_, tmpUnitCell,
                       isSymmetric && hasGroup());
   }

   // Field Inspection

   /*
   * Test if an real field DFT has the declared space group symmetry.
   */
   template <int D, class T>
   bool FieldIo<D,T>::hasSymmetry(
                              RFieldDft<D,T> const & in,
                              double epsilon,
                              bool verbose) const
   {
      UTIL_CHECK(in.isAllocated());
      UTIL_CHECK(in.meshDimensions() == mesh().dimensions());

      // Copy k-grid data from device to const host container
      HostRecvArray<ComplexT,T> hostField;
      hostField = in;

      // Check symmetry of k-grid data on host, return result
      bool result;
      result = Pscf::hasSymmetry(hostField, 
                                 basis(), in.dftDimensions(),
                                 epsilon, verbose);
      hostField.dissociate();

      return result;
   }

   /*
   * Test if a single r-grid field has declared space group symmetry.
   * Return true if symmetric, false otherwise. Print error values
   * if verbose == true and hasSymmetry == false.
   */
   template <int D, class T>
   bool FieldIo<D,T>::hasSymmetry(
                              RField<D,T> const & in,
                              double epsilon,
                              bool verbose) const
   {
      checkAllocateField(workDft_, mesh().dimensions());
      fft().forwardTransform(in, workDft_);
      return hasSymmetry(workDft_, epsilon, verbose);
   }

   /*
   * Check if r-grid fields have declared space group symmetry.
   */
   template <int D, class T>
   bool FieldIo<D,T>::hasSymmetry(
                                  std::string const & inFileName,
                                  double epsilon) const
   {
      checkAllocateRGrid();

      // Read fields
      UnitCell<D> tmpUnitCell;
      readFieldsRGrid(inFileName, tmpFieldsRGrid_, tmpUnitCell);

      // Check symmetry for all fields
      for (int i = 0; i < nMonomer_; ++i) {
         bool symmetric;
         symmetric = hasSymmetry(tmpFieldsRGrid_[i], epsilon);
         if (!symmetric) {
            return false;
         }
      }
      return true;
   }

   /*
   * Compare two fields in basis format, write report to Log file.
   */
   template <int D, class T>
   void FieldIo<D,T>::compareFieldsBasis(
                        DArray< DArray<double> > const & field1,
                        DArray< DArray<double> > const & field2) const
   {
      BFieldComparison comparison(1);
      comparison.compare(field1, field2);

      Log::file() << "\n Basis expansion field comparison results"
                  << std::endl;
      Log::file() << "     Maximum Absolute Difference:   "
                  << comparison.maxDiff() << std::endl;
      Log::file() << "     Root-Mean-Square Difference:   "
                  << comparison.rmsDiff() << "\n" << std::endl;
   }

   template <int D, class T>
   void FieldIo<D,T>::compareFieldsBasis(
                                std::string const & filename1,
                                std::string const & filename2) const
   {
      DArray< DArray<double> > fields1, fields2;
      UnitCell<D> tmpUnitCell;
      // Unallocated arrays will be allocated in readFieldsBasis
      readFieldsBasis(filename1, fields1, tmpUnitCell);
      readFieldsBasis(filename2, fields2, tmpUnitCell);
      compareFieldsBasis(fields1, fields2);
   }

   /*
   * Compare arrays of fields in r-grid format, output report to Log file.
   */
   template <int D, class T>
   void FieldIo<D,T>::compareFieldsRGrid(
                             DArray< RField<D,T> > const & field1,
                             DArray< RField<D,T> > const & field2) const
   {
      RFieldComparison<D,T> comparison;
      comparison.compare(field1, field2);

      Log::file() << "\n Real-space field comparison results"
                  << std::endl;
      Log::file() << "     Maximum Absolute Difference:   "
                  << comparison.maxDiff() << std::endl;
      Log::file() << "     Root-Mean-Square Difference:   "
                  << comparison.rmsDiff() << "\n" << std::endl;
   }

   template <int D, class T>
   void FieldIo<D,T>::compareFieldsRGrid(
                                std::string const & filename1,
                                std::string const & filename2) const
   {
      DArray< RField<D,T> > fields1, fields2;
      UnitCell<D> tmpUnitCell;
      // Unallocated arrays will be allocated in readFieldsRGrid
      readFieldsRGrid(filename1, fields1, tmpUnitCell);
      readFieldsRGrid(filename2, fields2, tmpUnitCell);
      compareFieldsRGrid(fields1, fields2);
   }

   // Field Scaling

   /*
   * Multiply a single field in basis format by a constant factor.
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldBasis(
                              DArray<double> & field,
                              double factor) const
   {
      UTIL_CHECK(field.isAllocated());
      int n = field.capacity();
      for (int i = 0; i < n; ++i) {
         field[i] *= factor;
      }
   }

   /*
   * Rescale an array of basis format fields by a constant factor.
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldsBasis(
                              DArray< DArray<double> >& fields,
                              double factor) const
   {
      int n = fields.capacity();
      UTIL_CHECK(n > 0);
      int m = fields[0].capacity();
      for (int i = 0; i < n; ++i) {
         UTIL_CHECK(fields[i].capacity() == m);
         scaleFieldBasis(fields[i], factor);
      }
   }

   /*
   * Rescale basis format fields in files by a constant factor.
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldsBasis(
                                std::string const & inFileName,
                                std::string const & outFileName,
                                double factor) const
   {
      checkAllocateBasis(inFileName);
      UnitCell<D> tmpUnitCell;
      readFieldsBasis(inFileName, tmpFieldsBasis_, tmpUnitCell);
      scaleFieldsBasis(tmpFieldsBasis_, factor);
      writeFieldsBasis(outFileName, tmpFieldsBasis_, tmpUnitCell);
   }

   /*
   * Rescale a single r-grid field by a constant factor. 
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldRGrid(
                             RField<D,T> & field,
                             double factor) const
   {
      UTIL_CHECK(field.isAllocated());
      VecOp::mulEqS(field, factor);
   }

   /*
   * Rescale r-grid fields by a constant factor.
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldsRGrid(
                              DArray< RField<D,T> > & fields,
                              double factor) const
   {
      int n = fields.capacity();
      for (int i = 0; i < n; ++i) {
         scaleFieldRGrid(fields[i], factor);
      }
   }

   /*
   * Rescale r-grid fields in files by a constant factor.
   */
   template <int D, class T>
   void FieldIo<D,T>::scaleFieldsRGrid(
                                std::string const & inFileName,
                                std::string const & outFileName,
                                double factor) const
   {
      checkAllocateRGrid();
      UnitCell<D> tmpUnitCell;
      bool isSymmetric;
      isSymmetric = readFieldsRGrid(inFileName, tmpFieldsRGrid_,
                                    tmpUnitCell);
      scaleFieldsRGrid(tmpFieldsRGrid_, factor);
      // Declare the group only if the input file and the system have one
      writeFieldsRGrid(outFileName, tmpFieldsRGrid_, tmpUnitCell,
                       isSymmetric && hasGroup());
   }

   // Computation of Estimated W Fields

   /*
   * Convert an array of c fields to estimated w fields, in basis form.
   */
   template <int D, class T>
   void FieldIo<D,T>::estimateWBasis(
                       DMatrix<double> const & chi,
                       DArray< DArray<double> > & fields) const
   {
      // Check dimensions
      UTIL_CHECK(fields.capacity() == nMonomer_);
      UTIL_CHECK(chi.capacity1() == nMonomer_);
      UTIL_CHECK(chi.capacity2() == nMonomer_);
      const int nb = fields[0].capacity();
      for (int i = 0; i < nMonomer_; ++i) {
         UTIL_CHECK(fields[i].capacity() == nb);
      }

      // Allocate small work array (one element per monomer type)
      DArray<double> wtmp;
      wtmp.allocate(nMonomer_);

      // Compute estimated w fields from c fields - convert in place
      int i, j, k;
      for (i = 0; i < nb; ++i) {
         for (j = 0; j < nMonomer_;  ++j) {
            wtmp[j] = 0.0;
            for (k = 0; k < nMonomer_; ++k) {
               wtmp[j] += chi(j,k)*fields[k][i];
            }
         }
         for (j = 0; j < nMonomer_;  ++j) {
            fields[j][i] = wtmp[j];
         }
      }

   }

   /*
   * Convert a file of c fields to estimated w fields, in basis format.
   */
   template <int D, class T>
   void FieldIo<D,T>::estimateWBasis(
                       std::string const & inFileName,
                       std::string const & outFileName,
                       DMatrix<double> const & chi) const
   {
      // Preconditions
      UTIL_CHECK(chi.capacity1() == nMonomer_);;
      UTIL_CHECK(chi.capacity2() == nMonomer_);;

      // Set and check nb = number of basis functions
      checkAllocateBasis(inFileName);
      UTIL_CHECK(basis().isInitialized());
      const int nb = basis().nBasis();
      UTIL_CHECK(nb > 0);

      // Open input file
      std::ifstream in;
      fileMaster().openInputFile(inFileName, in);

      // Read input file header
      int nMonomerIn;
      bool isSymmetric;
      UnitCell<D> tmpUnitCell;
      readFieldHeader(in, nMonomerIn, tmpUnitCell, isSymmetric);
      int nBasisIn = readNBasis(in);
      UTIL_CHECK(nMonomer_ == nMonomerIn);
      UTIL_CHECK(isSymmetric);

      // Read c field data into tmpFieldsBasis_
      Pscf::readBasisData(in, tmpFieldsBasis_,
                          tmpUnitCell, mesh(), basis(), nBasisIn);
      in.close();

      // Compute estimated w, stored in tmpFilesBasis_
      estimateWBasis(chi, tmpFieldsBasis_);

      // Open and write output file
      std::ofstream out;
      fileMaster().openOutputFile(outFileName, out);
      writeFieldsBasis(out, tmpFieldsBasis_, tmpUnitCell);
   }


   // Grid manipulation utilities

   /*
   * Replicate the unit cell for an array of r-grid fields.
   */
   template <int D, class T>
   void FieldIo<D,T>::replicateUnitCell(
                              std::ostream &out,
                              DArray< RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              IntVec<D> const & replicas) const

   {
      // Inspect fields to obtain nMonomer and meshDimensions
      int nMonomer;
      IntVec<D> meshDimensions;
      inspectFields(fields, nMonomer, meshDimensions);
      UTIL_CHECK(meshDimensions == mesh().dimensions());

      // Copy r-grid input from device to host
      DArray< HostRecvArray<RealT,T> > hostFields;
      copyArrays(hostFields, fields);

      // Compute replicated fields and write to a file
      Pscf::replicateUnitCell(out, hostFields, meshDimensions,
                              unitCell, replicas);

      dissociateArrays(hostFields);
   }

   /*
   * Expand spatial dimension of an array of r-grid fields.
   */
   template <int D, class T>
   void FieldIo<D,T>::expandRGridDimension(
                              std::ostream &out,
                              DArray< RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              int d,
                              DArray<int> const& newGridDimensions) const
   {
      // Inspect fields to obtain nMonomer and meshDimensions
      int nMonomer;
      IntVec<D> meshDimensions;
      inspectFields(fields, nMonomer, meshDimensions);
      UTIL_CHECK(meshDimensions == mesh().dimensions());

      // Copy k-grid data from device to const host container
      DArray< HostRecvArray<RealT,T> > hostFields;
      copyArrays(hostFields, fields);

      Pscf::expandRGridDimension(out, hostFields, meshDimensions,
                                 unitCell, d, newGridDimensions);

      dissociateArrays(hostFields);
   }

   /*
   * Replicate unit cell a specified number of times in each direction.
   */
   template <int D, class T>
   void FieldIo<D,T>::replicateUnitCell(
                              std::string filename,
                              DArray<RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell,
                              IntVec<D> const & replicas) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      replicateUnitCell(file, fields, unitCell, replicas);
      file.close();
   }

   /*
   * Replicate unit cell a specified number of times in each direction.
   */
   template <int D, class T>
   void FieldIo<D,T>::replicateUnitCell(
                                std::string const & inFileName,
                                std::string const & outFileName,
                                IntVec<D> const & replicas) const
   {
      checkAllocateRGrid();
      UnitCell<D> tmpUnitCell;
      readFieldsRGrid(inFileName, tmpFieldsRGrid_, tmpUnitCell);
      replicateUnitCell(outFileName, tmpFieldsRGrid_, tmpUnitCell,
                        replicas);
   }

   /*
   * Expand the number of spatial dimensions of an RField.
   */
   template <int D, class T>
   void FieldIo<D,T>::expandRGridDimension(
                              std::string filename,
                              DArray<RField<D,T> > const & fields,
                              UnitCell<D> const & unitCell, int d,
                              DArray<int> newGridDimensions) const
   {
      std::ofstream file;
      fileMaster().openOutputFile(filename, file);
      expandRGridDimension(file, fields, unitCell, d, newGridDimensions);
      file.close();
   }

   /*
   * Expand the number of spatial dimensions of an RField.
   */
   template <int D, class T>
   void FieldIo<D,T>::expandRGridDimension(
                                std::string const & inFileName,
                                std::string const & outFileName,
                                int d,
                                DArray<int> newGridDimensions) const
   {
      checkAllocateRGrid();
      UnitCell<D> tmpUnitCell;
      readFieldsRGrid(inFileName, tmpFieldsRGrid_, tmpUnitCell);
      expandRGridDimension(outFileName, tmpFieldsRGrid_, tmpUnitCell,
                           d, newGridDimensions);
   }

   // File Header IO Utilities

   /*
   * Read common part of field header.
   *
   * Extracts number of monomers (i.e., number of fields) and unitCell
   * data (lattice type and parameters) from the file, and returns these
   * via non-const reference parameters nMonomer and unitCell.
   *
   * Also validates lattice type and groupName (if any), and constructs
   * a symmetry-adapted basis if there is a group but no basis.
   */
   template <int D, class T>
   void FieldIo<D,T>::readFieldHeader(
                              std::istream& in,
                              int& nMonomer,
                              UnitCell<D>& unitCell,
                              bool & isSymmetric) const
   {
      // Preconditions
      UTIL_CHECK(latticePtr_);
      if (unitCell.lattice() == UnitCell<D>::Null) {
         UTIL_CHECK(unitCell.nParameter() == 0);
      } else {
         UTIL_CHECK(unitCell.nParameter() > 0);
         UTIL_CHECK(unitCell.lattice() == lattice());
      }

      // Read field header to set unitCell, groupNameIn, nMonomer
      int ver1, ver2;
      std::string groupNameIn;

      Pscf::readFieldHeader(in, ver1, ver2, unitCell,
                            groupNameIn, nMonomer);
      // Note: Function definition in pscf/fieldIo/fieldHeader.tpp

      // Checks of data from header
      UTIL_CHECK(ver1 == 1);
      //UTIL_CHECK(ver2 == 0);
      UTIL_CHECK(unitCell.isInitialized());
      UTIL_CHECK(unitCell.lattice() != UnitCell<D>::Null);
      UTIL_CHECK(unitCell.nParameter() > 0);

      // Validate or initialize lattice type
      if (lattice() != unitCell.lattice()) {
         Log::file() << std::endl
               << "Error - Mismatched lattice types "
               << "in FieldIo function readFieldHeader:\n"
               << "  FieldIo::lattice  :" << lattice() << "\n"
               << "  Unit cell lattice :" << unitCell.lattice()
               << "\n";
         UTIL_THROW("Mismatched lattice types");
      }

      // Check for presence of group name in the field file header
      isSymmetric = false;
      if (groupNameIn != "") {
         isSymmetric = true;
      }

      // Process group and basis (if any)
      if (hasGroup()) {

         // Check consistency of groupName values
         if (isSymmetric) {
            UTIL_CHECK(groupNamePtr_);
            if (groupNameIn != groupName()) {
               Log::file() << std::endl
                  << "Error - Mismatched group names in "
                  << "FieldIo member function readFieldHeader:\n"
                  << "  FieldIo::groupName :" << groupName() << "\n"
                  << "  Field file header  :" << groupNameIn << "\n";
               UTIL_THROW("Mismatched group names");
            }
         }

         // If there is a group but no basis, construct a basis
         UTIL_CHECK(basisPtr_);
         if (!basis().isInitialized()) {
            basisPtr_->makeBasis(mesh(), unitCell, group());
         }
         UTIL_CHECK(basis().isInitialized());

      } else {

         if (isSymmetric) {
            Log::file() << std::endl
               << "Warning: Group name found in a field file header"
               << "but no group declared in the parameter file.\n";
         }

      }

   }

   /*
   * Write a field file header.
   */
   template <int D, class T>
   void FieldIo<D,T>::writeFieldHeader(
                              std::ostream &out,
                              int nMonomer,
                              UnitCell<D> const & unitCell,
                              bool isSymmetric) const
   {
      int v1 = 1;
      int v2 = 0;
      std::string gName = "";
      if (isSymmetric) {
         UTIL_CHECK(hasGroup());
         gName = groupName();
      }
      Pscf::writeFieldHeader(out, v1, v2, unitCell,
                             gName, nMonomer);
      // Note: This function is defined in pscf/fieldIo/fieldHeader.tpp
   }

   // Protected functions to check and allocate private workspace arrays

   /*
   * If necessary, allocate r-grid workspace.
   */
   template <int D, class T>
   void FieldIo<D,T>::checkAllocateRGrid() const
   {
      if (isAllocatedRGrid_) return;

      UTIL_CHECK(nMonomer_ > 0);
      UTIL_CHECK(mesh().size() > 0);
      IntVec<D> const & meshDimensions = mesh().dimensions();
      tmpFieldsRGrid_.allocate(nMonomer_);
      for (int i = 0; i < nMonomer_; ++i) {
         tmpFieldsRGrid_[i].allocate(meshDimensions);
      }
      isAllocatedRGrid_ = true;
   }

   /*
   * If necessary, allocate k-grid field workspace.
   */
   template <int D, class T>
   void FieldIo<D,T>::checkAllocateKGrid() const
   {
      if (isAllocatedKGrid_) return;

      UTIL_CHECK(nMonomer_ > 0);
      UTIL_CHECK(mesh().size() > 0);
      IntVec<D> const & meshDimensions = mesh().dimensions();
      tmpFieldsKGrid_.allocate(nMonomer_);
      for (int i = 0; i < nMonomer_; ++i) {
         tmpFieldsKGrid_[i].allocate(meshDimensions);
      }
      isAllocatedKGrid_ = true;
   }

   /*
   * If necessary, allocate basis field workspace.
   */
   template <int D, class T>
   void FieldIo<D,T>::checkAllocateBasis( std::string const & inFileName) 
   const
   {
      if (isAllocatedBasis_) return;

      UTIL_CHECK(nMonomer_ > 0);
      UTIL_CHECK(hasGroup());
      if (!basis().isInitialized()) {
         // Peek at field header to initialize basis
         std::ifstream file;
         fileMaster().openInputFile(inFileName, file);
         int nMonomerIn;
         bool isSymmetricIn;
         UnitCell<D> tmpUnitCell;
         readFieldHeader(file, nMonomerIn, tmpUnitCell, isSymmetricIn);
         // Note: readFieldHeader can initialize basis if needed
         file.close();
      }
      UTIL_CHECK(basis().isInitialized());
      int nBasis = basis().nBasis();
      UTIL_CHECK(nBasis > 0);
      tmpFieldsBasis_.allocate(nMonomer_);
      for (int i = 0; i < nMonomer_; ++i) {
         DArray<double>& field = tmpFieldsBasis_[i];
         field.allocate(nBasis);
         for (int j = 0; j < nBasis; ++j) {
            field[j] = 0.0;
         }
      }
      isAllocatedBasis_ = true;
   }

} // namespace Rp
} // namespace Pscf
#endif
