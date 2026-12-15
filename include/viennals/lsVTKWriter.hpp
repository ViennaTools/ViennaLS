#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <lsFileFormats.hpp>
#include <lsMesh.hpp>

#include <vcLogger.hpp>
#include <vcSmartPointer.hpp>

#ifdef VIENNALS_USE_VTK
#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkFloatArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkSmartPointer.h>
#include <vtkXMLPolyDataWriter.h>

#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkZLibDataCompressor.h>
#endif // VIENNALS_USE_VTK

#ifdef _OPENMP
#include <omp.h>
#endif

namespace viennals {

using namespace viennacore;

/// Class handling the output of an Mesh<> to VTK file types.
template <class T> class VTKWriter {
  using MetaDataType = std::unordered_map<std::string, std::vector<double>>;

  SmartPointer<Mesh<T>> mesh = nullptr;
  FileFormatEnum fileFormat = FileFormatEnum::VTK_AUTO;
  std::string fileName;
  MetaDataType metaData;

#ifdef VIENNALS_USE_VTK
  template <class In, class Out>
  void addDataFromMesh(const In &inData, Out outData) const {
    // now add pointData
    for (unsigned i = 0; i < inData.getScalarDataSize(); ++i) {
      vtkSmartPointer<vtkFloatArray> pointData =
          vtkSmartPointer<vtkFloatArray>::New();
      pointData->SetNumberOfComponents(1);
      pointData->SetName(inData.getScalarDataLabel(i).c_str());
      auto scalars = *(inData.getScalarData(i));
      for (unsigned j = 0; j < inData.getScalarData(i)->size(); ++j) {
        pointData->InsertNextValue(scalars[j]);
      }
      outData->AddArray(pointData);
    }

    // now add vector data
    for (unsigned i = 0; i < inData.getVectorDataSize(); ++i) {
      vtkSmartPointer<vtkFloatArray> vectorData =
          vtkSmartPointer<vtkFloatArray>::New();
      vectorData->SetNumberOfComponents(3);
      vectorData->SetName(inData.getVectorDataLabel(i).c_str());
      auto vectors = *(inData.getVectorData(i));
      for (unsigned j = 0; j < inData.getVectorData(i)->size(); ++j) {
        vectorData->InsertNextTuple3(vectors[j][0], vectors[j][1],
                                     vectors[j][2]);
      }
      outData->AddArray(vectorData);
    }
  }

  void addMetaDataToVTK(vtkDataSet *data) const {
    if (metaData.empty()) {
      return;
    }

    // add metadata to field data
    vtkSmartPointer<vtkFieldData> fieldData = data->GetFieldData();
    for (const auto &meta : metaData) {
      if (meta.second.empty())
        continue; // skip empty metadata

      vtkSmartPointer<vtkFloatArray> metaDataArray =
          vtkSmartPointer<vtkFloatArray>::New();
      metaDataArray->SetName(meta.first.c_str());
      metaDataArray->SetNumberOfValues(meta.second.size());
      for (size_t i = 0; i < meta.second.size(); ++i) {
        metaDataArray->SetValue(i, meta.second[i]);
      }
      fieldData->AddArray(metaDataArray);
    }
  }
#endif // VIENNALS_USE_VTK

public:
  VTKWriter() = default;

  VTKWriter(SmartPointer<Mesh<T>> passedMesh) : mesh(passedMesh) {}

  VTKWriter(SmartPointer<Mesh<T>> passedMesh, std::string passedFileName)
      : mesh(passedMesh), fileName(std::move(passedFileName)) {}

  VTKWriter(SmartPointer<Mesh<T>> passedMesh, FileFormatEnum passedFormat,
            std::string passedFileName)
      : mesh(passedMesh), fileFormat(passedFormat),
        fileName(std::move(passedFileName)) {}

  void setMesh(SmartPointer<Mesh<T>> passedMesh) { mesh = passedMesh; }

  /// set file format for file to write. Defaults to VTK_LEGACY.
  void setFileFormat(FileFormatEnum passedFormat) { fileFormat = passedFormat; }

  /// set file name for file to write
  void setFileName(std::string passedFileName) {
    fileName = std::move(passedFileName);
  }

  void setMetaData(const MetaDataType &passedMetaData) {
    metaData = passedMetaData;
  }

  void addMetaData(const std::string &key, double value) {
    metaData[key] = std::vector<double>{value};
  }

  void addMetaData(const std::string &key, const std::vector<double> &values) {
    metaData[key] = values;
  }

  void addMetaData(const MetaDataType &newMetaData) {
    for (const auto &pair : newMetaData) {
      metaData[pair.first] = pair.second;
    }
  }

  void apply() {
    // check mesh
    if (mesh == nullptr) {
      Logger::getInstance()
          .addError("No mesh was passed to VTKWriter.")
          .print();
      return;
    }
    // check filename
    if (fileName.empty()) {
      VIENNACORE_LOG_ERROR("No file name specified for VTKWriter.");
      return;
    }
    if (mesh->nodes.empty()) {
      VIENNACORE_LOG_WARNING("Writing empty mesh.");
      return;
    }

    if (fileFormat == FileFormatEnum::VTK_AUTO) {
      auto dotPos = fileName.rfind('.');
      if (dotPos == std::string::npos) {
        fileFormat = FileFormatEnum::VTP;
      } else {
        auto ending = fileName.substr(dotPos);
        if (ending == ".vtk") {
          fileFormat = FileFormatEnum::VTK_LEGACY;
        } else if (ending == ".vtp") {
          fileFormat = FileFormatEnum::VTP;
        } else if (ending == ".vtu") {
          fileFormat = FileFormatEnum::VTU;
        } else {
          Logger::getInstance()
              .addError("No valid file format found based on the file ending "
                        "passed to VTKWriter.")
              .print();
          return;
        }
      }
    }

    // check file format
    switch (fileFormat) {
    case FileFormatEnum::VTK_LEGACY:
      writeVTKLegacy(fileName);
      break;
#ifdef VIENNALS_USE_VTK
    case FileFormatEnum::VTP:
      writeVTP(fileName);
      break;
    case FileFormatEnum::VTU:
      writeVTU(fileName);
      break;
#else
    case FileFormatEnum::VTP:
    case FileFormatEnum::VTU:
      VIENNACORE_LOG_WARNING(
          "VTKWriter was built without VTK support. Falling back "
          "to VTK_LEGACY.");
      writeVTKLegacy(fileName);
      break;
#endif
    default:
      VIENNACORE_LOG_ERROR("No valid file format set for VTKWriter.");
    }
  }

private:
#ifdef VIENNALS_USE_VTK
  void writeVTP(std::string filename) const {
    if (mesh == nullptr) {
      Logger::getInstance()
          .addError("No mesh was passed to VTKWriter.")
          .print();
      return;
    }

    if (filename.find(".vtp") != filename.size() - 4)
      filename += ".vtp";
    vtkSmartPointer<vtkPolyData> polyData = vtkSmartPointer<vtkPolyData>::New();

    // Points
    vtkSmartPointer<vtkPoints> polyPoints = vtkSmartPointer<vtkPoints>::New();
    for (auto it = mesh->getNodes().begin(); it != mesh->getNodes().end();
         ++it) {
      polyPoints->InsertNextPoint((*it)[0], (*it)[1], (*it)[2]);
    }
    polyData->SetPoints(polyPoints);

    // Vertices
    if (mesh->vertices.size() > 0) {
      vtkSmartPointer<vtkCellArray> polyCells =
          vtkSmartPointer<vtkCellArray>::New();
      for (auto it = mesh->vertices.begin(); it != mesh->vertices.end(); ++it) {
        polyCells->InsertNextCell(1);
        polyCells->InsertCellPoint((*it)[0]);
      }
      polyData->SetVerts(polyCells);
    }

    // Lines
    if (mesh->lines.size() > 0) {
      vtkSmartPointer<vtkCellArray> polyCells =
          vtkSmartPointer<vtkCellArray>::New();
      for (auto it = mesh->lines.begin(); it != mesh->lines.end(); ++it) {
        polyCells->InsertNextCell(2);
        for (unsigned i = 0; i < 2; ++i) {
          polyCells->InsertCellPoint((*it)[i]);
        }
      }
      polyData->SetLines(polyCells);
    }

    // Triangles
    if (mesh->triangles.size() > 0) {
      vtkSmartPointer<vtkCellArray> polyCells =
          vtkSmartPointer<vtkCellArray>::New();
      for (auto it = mesh->triangles.begin(); it != mesh->triangles.end();
           ++it) {
        polyCells->InsertNextCell(3);
        for (unsigned i = 0; i < 3; ++i) {
          polyCells->InsertCellPoint((*it)[i]);
        }
      }
      polyData->SetPolys(polyCells);
    }

    addDataFromMesh(mesh->pointData, polyData->GetPointData());
    addDataFromMesh(mesh->cellData, polyData->GetCellData());
    addMetaDataToVTK(polyData);

    vtkSmartPointer<vtkXMLPolyDataWriter> pwriter =
        vtkSmartPointer<vtkXMLPolyDataWriter>::New();
    pwriter->SetFileName(filename.c_str());
    pwriter->SetInputData(polyData);
    pwriter->Write();
  }

  /// Writes the file the vtkXMLUnstructuredGridWriter of VTK 9.1 writes, byte
  /// for byte, with the same arrays in the same order and with the same
  /// attributes (Float32 data and points, Int64 connectivity with the legacy
  /// end offsets of format version 0.1, UInt8 cell types, the value ranges of
  /// the data arrays). Every appended array is zlib-compressed at zlib's
  /// default level in blocks of 32768 bytes and base64 encoded. The arrays are
  /// filled, their blocks compressed and the base64 encoded on all threads,
  /// where VTK compresses block after block on one thread. The files keep the
  /// base64 encoding of VTK, since meshio 5.3.5 reads raw appended data, a
  /// quarter smaller, far more slowly.
  ///
  /// No array is copied whole. A thread fills one block of an array straight
  /// from the mesh and compresses it, and only the compressed blocks are kept
  /// until the file is written, so besides the mesh the writer holds the
  /// compressed file. VTK's writer holds a copy of the whole mesh in a grid of
  /// its own.
  void writeVTU(std::string filename) const {
    if (mesh == nullptr) {
      Logger::getInstance()
          .addError("No mesh was passed to VTKWriter.")
          .print();
      return;
    }

    if (filename.find(".vtu") != filename.size() - 4)
      filename += ".vtu";

    constexpr size_t kBlock = 32768;
#ifdef _OPENMP
    const int nThreads = std::max(1, omp_get_max_threads());
#else
    const int nThreads = 1;
#endif
    // per thread, made before any parallel region: a compressor, one block
    // of an array (8-byte words, aligned for every element type) and the
    // block compressed
    std::vector<vtkSmartPointer<vtkZLibDataCompressor>> zlib(nThreads);
    std::vector<std::vector<std::uint64_t>> rawBlock(nThreads);
    std::vector<std::vector<unsigned char>> packed(nThreads);
    for (int t = 0; t < nThreads; ++t) {
      zlib[t] = vtkSmartPointer<vtkZLibDataCompressor>::New();
      zlib[t]->SetCompressionLevel(6); // zlib's default, which VTK writes
      rawBlock[t].resize(kBlock / sizeof(std::uint64_t));
      packed[t].resize(zlib[t]->GetMaximumCompressionSpace(kBlock));
    }
    auto threadNum = []() {
#ifdef _OPENMP
      return omp_get_thread_num();
#else
      return 0;
#endif
    };

    struct Array {
      std::string section; ///< FieldData, PointData, CellData, Points, Cells
      std::string name, type;
      int components = 1;
      size_t tuples = 0;
      size_t bytes = 0;    ///< uncompressed
      bool ranged = false; ///< RangeMin and RangeMax written (data arrays)
      double lo = 0, hi = 0;
      std::vector<std::vector<unsigned char>> blocks; ///< compressed
    };
    std::vector<Array> arrays;
    bool failed = false;

    // an array of `count` elements of the type of `tag`, compressed block by
    // block on all threads; fill(e0, e1, out) writes its elements e0 to
    // e1 - 1, so no thread holds more of the array than one block. A block is
    // 32768 bytes, a whole number of elements of every type.
    auto pack = [&](Array &a, size_t count, auto tag, const auto &fill) {
      using E = decltype(tag);
      constexpr size_t per = kBlock / sizeof(E);
      a.bytes = count * sizeof(E);
      const size_t nb = (count + per - 1) / per;
      a.blocks.assign(nb, {});
      bool bad = false;
#pragma omp parallel for schedule(dynamic, 4) reduction(|| : bad)
      for (long long b = 0; b < static_cast<long long>(nb); ++b) {
        const int t = threadNum();
        const size_t e0 = static_cast<size_t>(b) * per;
        const size_t e1 = std::min(count, e0 + per);
        E *out = reinterpret_cast<E *>(rawBlock[t].data());
        fill(e0, e1, out);
        auto &buf = packed[t];
        const size_t c = zlib[t]->Compress(
            reinterpret_cast<const unsigned char *>(out), (e1 - e0) * sizeof(E),
            buf.data(), buf.size());
        if (c == 0)
          bad = true;
        a.blocks[b].assign(buf.begin(), buf.begin() + c);
      }
      failed = failed || bad;
    };

    // a Float32 array, with its range as VTK computes it: over the values,
    // or over the lengths of the tuples for several components, without NaN
    auto floats = [&](const std::string &section, const std::string &name,
                      int components, size_t tuples, const auto &value) {
      Array a;
      a.section = section;
      a.name = name;
      a.type = "Float32";
      a.components = components;
      a.tuples = tuples;
      a.ranged = true;
      double lo = std::numeric_limits<double>::infinity();
      double hi = -std::numeric_limits<double>::infinity();
#pragma omp parallel for schedule(static) reduction(min : lo) reduction(max : hi)
      for (long long j = 0; j < static_cast<long long>(tuples); ++j) {
        double r = 0;
        if (components == 1) {
          r = static_cast<float>(value(j, 0));
        } else {
          for (int c = 0; c < components; ++c) {
            const double v = static_cast<float>(value(j, c));
            r += v * v;
          }
          r = std::sqrt(r);
        }
        if (std::isnan(r))
          continue;
        lo = std::min(lo, r);
        hi = std::max(hi, r);
      }
      if (lo > hi) { // no value: the range VTK writes then
        lo = 1.0e+299;
        hi = -1.0e+299;
      }
      a.lo = lo;
      a.hi = hi;
      pack(a, tuples * static_cast<size_t>(components), float{},
           [&](size_t e0, size_t e1, float *out) {
             size_t j = e0 / static_cast<size_t>(components);
             int c = static_cast<int>(e0 % static_cast<size_t>(components));
             for (size_t e = e0; e < e1; ++e) {
               *out++ = static_cast<float>(value(j, c));
               if (++c == components) {
                 c = 0;
                 ++j;
               }
             }
           });
      arrays.push_back(std::move(a));
    };
    auto addData = [&](const std::string &section, const auto &inData) {
      for (unsigned i = 0; i < inData.getScalarDataSize(); ++i) {
        const auto &v = *inData.getScalarData(i);
        floats(section, inData.getScalarDataLabel(i), 1, v.size(),
               [&](long long j, int) { return v[j]; });
      }
      for (unsigned i = 0; i < inData.getVectorDataSize(); ++i) {
        const auto &v = *inData.getVectorData(i);
        floats(section, inData.getVectorDataLabel(i), 3, v.size(),
               [&](long long j, int c) { return v[j][c]; });
      }
    };

    // ---- the arrays in the order they appear in the file
    for (const auto &meta : metaData) {
      if (meta.second.empty())
        continue; // skip empty metadata
      const auto &v = meta.second;
      floats("FieldData", meta.first, 1, v.size(),
             [&](long long j, int) { return v[j]; });
    }
    addData("PointData", mesh->pointData);
    addData("CellData", mesh->cellData);
    const auto &nodes = mesh->getNodes();
    floats("Points", "Points", 3, nodes.size(),
           [&](long long j, int c) { return nodes[j][c]; });

    // cells: vertices, lines, triangles, tetras, hexas, in that order
    const size_t counts[5] = {mesh->vertices.size(), mesh->lines.size(),
                              mesh->triangles.size(), mesh->tetras.size(),
                              mesh->hexas.size()};
    const int width[5] = {1, 2, 3, 4, 8};
    const unsigned char vtkType[5] = {1, 3, 5, 10, 12};
    size_t numCells = 0, numConn = 0;
    size_t firstCell[5], firstConn[5];
    for (int k = 0; k < 5; ++k) {
      firstCell[k] = numCells;
      firstConn[k] = numConn;
      numCells += counts[k];
      numConn += counts[k] * width[k];
    }
    auto cellArray = [&](const char *name, const char *type, size_t tuples) {
      Array a;
      a.section = "Cells";
      a.name = name;
      a.type = type;
      a.tuples = tuples;
      return a;
    };
    // the category of element e of arrays that run through the categories in
    // order, category k from first[k] on: the last k starting at or before
    // e, which is never an empty category
    auto category = [](const size_t *first, size_t e) {
      int k = 4;
      while (k > 0 && e < first[k])
        --k;
      return k;
    };
    auto vertex = [&](int k, size_t j, int v) -> std::int64_t {
      switch (k) {
      case 0:
        return mesh->vertices[j][v];
      case 1:
        return mesh->lines[j][v];
      case 2:
        return mesh->triangles[j][v];
      case 3:
        return mesh->tetras[j][v];
      default:
        return mesh->hexas[j][v];
      }
    };
    {
      Array a = cellArray("connectivity", "Int64", numConn);
      pack(a, numConn, std::int64_t{},
           [&](size_t e0, size_t e1, std::int64_t *out) {
             int k = category(firstConn, e0);
             size_t j = (e0 - firstConn[k]) / width[k];
             int v = static_cast<int>((e0 - firstConn[k]) % width[k]);
             for (size_t e = e0; e < e1; ++e) {
               *out++ = vertex(k, j, v);
               if (++v == width[k]) {
                 v = 0;
                 if (++j == counts[k]) {
                   j = 0;
                   do
                     ++k;
                   while (k < 5 && counts[k] == 0);
                 }
               }
             }
           });
      arrays.push_back(std::move(a));
    }
    {
      // the legacy offsets: where each cell's connectivity ends
      Array a = cellArray("offsets", "Int64", numCells);
      pack(a, numCells, std::int64_t{},
           [&](size_t e0, size_t e1, std::int64_t *out) {
             for (size_t e = e0; e < e1; ++e) {
               const int k = category(firstCell, e);
               *out++ = static_cast<std::int64_t>(
                   firstConn[k] + (e - firstCell[k] + 1) * width[k]);
             }
           });
      arrays.push_back(std::move(a));
    }
    {
      Array a = cellArray("types", "UInt8", numCells);
      pack(a, numCells, std::uint8_t{},
           [&](size_t e0, size_t e1, std::uint8_t *out) {
             for (size_t e = e0; e < e1; ++e)
               *out++ = vtkType[category(firstCell, e)];
           });
      arrays.push_back(std::move(a));
    }
    if (failed) {
      Logger::getInstance()
          .addError("VTKWriter: compressing " + filename + " failed.")
          .print();
      return;
    }

    // ---- the block headers, in UInt32 words as VTK writes them, and each
    // array's offset in the appended data: the characters of the base64 text
    // before it
    auto b64Length = [](size_t n) { return (n + 2) / 3 * 4; };
    std::vector<std::vector<unsigned char>> headers(arrays.size());
    std::vector<size_t> offset(arrays.size(), 0);
    size_t running = 0;
    for (size_t i = 0; i < arrays.size(); ++i) {
      const auto &a = arrays[i];
      std::vector<std::uint32_t> h{static_cast<std::uint32_t>(a.blocks.size()),
                                   static_cast<std::uint32_t>(kBlock),
                                   static_cast<std::uint32_t>(a.bytes % kBlock)};
      size_t data = 0;
      for (const auto &b : a.blocks) {
        h.push_back(static_cast<std::uint32_t>(b.size()));
        data += b.size();
      }
      headers[i].resize(h.size() * sizeof(std::uint32_t));
      std::memcpy(headers[i].data(), h.data(), headers[i].size());
      offset[i] = running;
      running += b64Length(headers[i].size()) + b64Length(data);
    }

    // ---- the XML, byte for byte as VTK writes it: an attribute whose value
    // VTK fills in after the data keeps the 20 characters VTK reserves for it
    auto escaped = [](const std::string &t) {
      std::string o;
      for (const char ch : t) {
        if (ch == '&')
          o += "&amp;";
        else if (ch == '<')
          o += "&lt;";
        else if (ch == '>')
          o += "&gt;";
        else if (ch == '"')
          o += "&quot;";
        else
          o += ch;
      }
      return o;
    };
    auto reserved = [](const std::string &name, const std::string &value) {
      std::string s = " " + name + "=\"" + value + "\"";
      if (value.size() < 20)
        s.append(20 - value.size(), ' ');
      return s;
    };
    auto number = [](double v) { // the digits of VTK's ranges
      std::ostringstream o;
      o.imbue(std::locale::classic());
      o << std::setprecision(11) << v;
      return o.str();
    };
    const std::uint16_t one = 1;
    const bool little = *reinterpret_cast<const unsigned char *>(&one) == 1;
    std::string xml = "<?xml version=\"1.0\"?>\n"
                      "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" "
                      "byte_order=\"";
    xml += little ? "LittleEndian" : "BigEndian";
    xml += "\" header_type=\"UInt32\" compressor=\"vtkZLibDataCompressor\">\n"
           "  <UnstructuredGrid>\n";
    auto dataArray = [&](size_t i, const std::string &indent) {
      const auto &a = arrays[i];
      xml += indent + "<DataArray type=\"" + a.type + "\" Name=\"" +
             escaped(a.name) + "\"";
      if (a.components != 1)
        xml += " NumberOfComponents=\"" + std::to_string(a.components) + "\"";
      if (a.section == "FieldData")
        xml += " NumberOfTuples=\"" + std::to_string(a.tuples) + "\"";
      xml += " format=\"appended\"";
      xml += reserved("RangeMin", a.ranged ? number(a.lo) : "");
      xml += reserved("RangeMax", a.ranged ? number(a.hi) : "");
      xml += reserved("offset", std::to_string(offset[i]));
      xml += "/>\n";
    };
    auto section = [&](const std::string &name, const std::string &indent,
                       bool alwaysOpen) {
      bool any = false;
      for (const auto &a : arrays)
        any = any || a.section == name;
      if (!any && !alwaysOpen)
        return;
      xml += indent + "<" + name + ">\n";
      for (size_t i = 0; i < arrays.size(); ++i)
        if (arrays[i].section == name)
          dataArray(i, indent + "  ");
      xml += indent + "</" + name + ">\n";
    };
    section("FieldData", "    ", false);
    xml += "    <Piece" + reserved("NumberOfPoints", std::to_string(nodes.size())) +
           reserved("NumberOfCells", std::to_string(numCells)) + ">\n";
    section("PointData", "      ", true);
    section("CellData", "      ", true);
    section("Points", "      ", true);
    section("Cells", "      ", true);
    xml += "    </Piece>\n"
           "  </UnstructuredGrid>\n"
           "  <AppendedData encoding=\"base64\">\n   _";

    std::ofstream file(filename, std::ios::binary);
    if (!file) {
      Logger::getInstance()
          .addError("VTKWriter: cannot open " + filename + " for writing.")
          .print();
      return;
    }
    file.write(xml.data(), static_cast<std::streamsize>(xml.size()));

    // ---- the appended data: per array the base64 of its header, then the
    // base64 of its compressed blocks as one stream, each padded with '=' as
    // VTK pads them. A stream is encoded in chunks of whole byte triplets, on
    // all threads.
    static const char kB64[] =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    constexpr size_t kChunk = size_t(3) << 20; // bytes per chunk, 3 MiB
    std::vector<unsigned char> pending;        // bytes not yet encoded
    std::vector<char> text;
    pending.reserve(kChunk);
    text.resize(kChunk / 3 * 4 + 4);
    auto flush = [&](bool last) {
      const size_t whole = pending.size() / 3 * 3;
      const long long triplets = static_cast<long long>(whole / 3);
#pragma omp parallel for schedule(static) if (triplets > 65536)
      for (long long k = 0; k < triplets; ++k) {
        const unsigned char *s = pending.data() + 3 * k;
        char *d = text.data() + 4 * k;
        d[0] = kB64[s[0] >> 2];
        d[1] = kB64[((s[0] & 3) << 4) | (s[1] >> 4)];
        d[2] = kB64[((s[1] & 15) << 2) | (s[2] >> 6)];
        d[3] = kB64[s[2] & 63];
      }
      size_t length = whole / 3 * 4;
      const size_t rest = pending.size() - whole;
      if (last && rest > 0) {
        const unsigned char s0 = pending[whole];
        const unsigned char s1 = rest > 1 ? pending[whole + 1] : 0;
        text[length++] = kB64[s0 >> 2];
        text[length++] = kB64[((s0 & 3) << 4) | (s1 >> 4)];
        text[length++] = rest > 1 ? kB64[(s1 & 15) << 2] : '=';
        text[length++] = '=';
        pending.clear();
      } else {
        pending.erase(pending.begin(), pending.begin() + whole);
      }
      file.write(text.data(), static_cast<std::streamsize>(length));
    };
    auto stream = [&](const std::vector<unsigned char> &bytes) {
      size_t at = 0;
      while (at < bytes.size()) {
        const size_t take = std::min(bytes.size() - at, kChunk - pending.size());
        pending.insert(pending.end(), bytes.begin() + at,
                       bytes.begin() + at + take);
        at += take;
        if (pending.size() == kChunk)
          flush(false);
      }
    };
    for (size_t i = 0; i < arrays.size(); ++i) {
      stream(headers[i]);
      flush(true);
      for (const auto &b : arrays[i].blocks)
        stream(b);
      flush(true);
    }
    const std::string tail = "\n  </AppendedData>\n</VTKFile>\n";
    file.write(tail.data(), static_cast<std::streamsize>(tail.size()));
    if (!file)
      Logger::getInstance()
          .addError("VTKWriter: writing " + filename + " failed.")
          .print();
  }

#endif // VIENNALS_USE_VTK

  void writeVTKLegacy(const std::string &filename) {
    if (mesh == nullptr) {
      Logger::getInstance()
          .addError("No mesh was passed to VTKWriter.")
          .print();
      return;
    }

    std::ofstream f(filename.c_str());

    f << "# vtk DataFile Version 2.0" << std::endl;
    f << ((!mesh->lines.empty()) ? 2 : 3) << "D Surface" << std::endl;
    f << "ASCII" << std::endl;
    f << "DATASET UNSTRUCTURED_GRID" << std::endl;
    f << "POINTS " << mesh->nodes.size() << " float" << std::endl;

    // print nodes
    for (unsigned int i = 0; i < mesh->nodes.size(); i++) {
      for (int j = 0; j < 3; j++)
        f << static_cast<float>(mesh->nodes[i][j]) << " ";
      f << std::endl;
    }

    const unsigned numberOfCells = mesh->vertices.size() + mesh->lines.size() +
                                   mesh->triangles.size() +
                                   mesh->tetras.size() + mesh->hexas.size();
    const unsigned cellDataSize =
        2 * mesh->vertices.size() + 3 * mesh->lines.size() +
        4 * mesh->triangles.size() + 5 * mesh->tetras.size() +
        9 * mesh->hexas.size();

    f << "CELLS " << numberOfCells << " " << cellDataSize << std::endl;

    // print elements
    for (unsigned int i = 0; i < mesh->vertices.size(); i++) {
      f << 1 << " " << mesh->vertices[i][0] << std::endl;
    }
    for (unsigned int i = 0; i < mesh->lines.size(); i++) {
      f << 2 << " ";
      for (int j = 0; j < 2; j++)
        f << mesh->lines[i][j] << " ";
      f << std::endl;
    }

    for (unsigned int i = 0; i < mesh->triangles.size(); i++) {
      f << 3 << " ";
      for (int j = 0; j < 3; j++)
        f << mesh->triangles[i][j] << " ";
      f << std::endl;
    }

    for (unsigned int i = 0; i < mesh->tetras.size(); i++) {
      f << 4 << " ";
      for (int j = 0; j < 4; j++)
        f << mesh->tetras[i][j] << " ";
      f << std::endl;
    }

    for (unsigned int i = 0; i < mesh->hexas.size(); i++) {
      f << 8 << " ";
      for (int j = 0; j < 8; j++)
        f << mesh->hexas[i][j] << " ";
      f << std::endl;
    }

    f << "CELL_TYPES " << numberOfCells << std::endl;
    for (unsigned i = 0; i < mesh->vertices.size(); ++i)
      f << 1 << std::endl;

    for (unsigned i = 0; i < mesh->lines.size(); ++i)
      f << 3 << std::endl;

    for (unsigned i = 0; i < mesh->triangles.size(); ++i)
      f << 5 << std::endl;

    for (unsigned i = 0; i < mesh->tetras.size(); ++i)
      f << 10 << std::endl;

    for (unsigned i = 0; i < mesh->hexas.size(); ++i)
      f << 12 << std::endl;

    // WRITE POINT DATA
    if (mesh->pointData.getScalarDataSize() ||
        mesh->pointData.getVectorDataSize()) {
      VIENNACORE_LOG_WARNING(
          "Point data output not supported for legacy VTK output. "
          "Point data is ignored.");
    }

    // WRITE SCALAR DATA
    if (mesh->cellData.getScalarDataSize()) {
      f << "CELL_DATA " << mesh->cellData.getScalarData(0)->size() << std::endl;
      for (unsigned i = 0; i < mesh->cellData.getScalarDataSize(); ++i) {
        auto scalars = *(mesh->cellData.getScalarData(i));
        f << "SCALARS " << mesh->cellData.getScalarDataLabel(i) << " float"
          << std::endl;
        f << "LOOKUP_TABLE default" << std::endl;
        for (unsigned j = 0; j < scalars.size(); ++j) {
          f << ((std::abs(scalars[j]) < 1e-6) ? 0.0 : scalars[j]) << std::endl;
        }
      }
    }

    // WRITE VECTOR DATA
    if (mesh->cellData.getVectorDataSize()) {
      if (!mesh->cellData.getScalarDataSize())
        f << "CELL_DATA " << mesh->cellData.getVectorData(0)->size()
          << std::endl;
      for (unsigned i = 0; i < mesh->cellData.getVectorDataSize(); ++i) {
        auto vectors = *(mesh->cellData.getVectorData(i));
        f << "VECTORS " << mesh->cellData.getVectorDataLabel(i) << " float"
          << std::endl;
        for (unsigned j = 0; j < vectors.size(); ++j) {
          for (unsigned k = 0; k < 3; ++k) {
            f << vectors[j][k] << " ";
          }
          f << std::endl;
        }
      }
    }

    f.close();
  }
};

} // namespace viennals
