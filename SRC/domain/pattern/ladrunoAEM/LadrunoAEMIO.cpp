// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// LadrunoAEMIO — Contract 1 `<stem>.aem.h5` reader & Contract 2 SWMR `.ladruno`
// minor v3 writer, mirroring WP-232's LadrunoMPMIO.

#include "LadrunoAEMIO.h"
#include "LadrunoAEMPattern.h"
#include "LadrunoAEMPattern3D.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <regex>
#include <sstream>
#include <thread>

#ifdef _HDF5
#include <Ladruno_GuardLock.h>
#include <Ladruno_Hdf5.h>
#include <OPS_Globals.h>
#endif

namespace ladruno_aem_io {

static const long long MAX_SAFE_ID = (1LL << 53) - 1;

#ifdef _HDF5

bool hdf5Available(void) { return true; }

namespace h5w = ladruno::h5;

namespace {

struct QuietH5 {
    H5E_auto2_t func;
    void* data;
    QuietH5() {
        H5Eget_auto2(H5E_DEFAULT, &func, &data);
        H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
    }
    ~QuietH5() {
        H5Eset_auto2(H5E_DEFAULT, func, data);
    }
};

bool hasAttr(hid_t obj, const char* name) { return H5Aexists(obj, name) > 0; }

bool typeIs(hid_t t, char kind, size_t size)
{
    if (t < 0 || H5Tget_size(t) != size) return false;
    const H5T_class_t c = H5Tget_class(t);
    if (kind == 'f') return c == H5T_FLOAT && H5Tget_order(t) == H5T_ORDER_LE;
    if (c != H5T_INTEGER) return false;
    if (size > 1 && H5Tget_order(t) != H5T_ORDER_LE) return false;
    return (kind == 'i') ? (H5Tget_sign(t) == H5T_SGN_2) : (H5Tget_sign(t) == H5T_SGN_NONE);
}

bool readAttrStr(hid_t obj, const char* name, std::string& out)
{
    out.clear();
    if (!hasAttr(obj, name)) return false;
    hid_t a = H5Aopen(obj, name, H5P_DEFAULT);
    if (a < 0) return false;
    hid_t t = H5Aget_type(a);
    bool ok = false;
    if (H5Tget_class(t) == H5T_STRING) {
        if (H5Tis_variable_str(t) > 0) {
            char* p = nullptr;
            hid_t mem = H5Tcopy(H5T_C_S1);
            H5Tset_size(mem, H5T_VARIABLE);
            H5Tset_cset(mem, H5T_CSET_UTF8);
            if (H5Aread(a, mem, &p) >= 0 && p != nullptr) {
                out.assign(p);
                ok = true;
                H5free_memory(p);
            }
            H5Tclose(mem);
        } else {
            const size_t n = H5Tget_size(t);
            std::vector<char> buf(n + 1, '\0');
            if (H5Aread(a, t, buf.data()) >= 0) {
                size_t len = 0;
                while (len < n && buf[len] != '\0') ++len;
                out.assign(buf.data(), len);
                ok = true;
            }
        }
    }
    H5Tclose(t);
    H5Aclose(a);
    return ok;
}

bool readAttrInt64(hid_t obj, const char* name, long long& out, size_t& width)
{
    if (!hasAttr(obj, name)) return false;
    hid_t a = H5Aopen(obj, name, H5P_DEFAULT);
    if (a < 0) return false;
    hid_t t = H5Aget_type(a);
    hid_t s = H5Aget_space(a);
    width = H5Tget_size(t);
    bool ok = (H5Tget_class(t) == H5T_INTEGER && H5Sget_simple_extent_npoints(s) >= 1);
    if (ok) {
        std::vector<long long> v(static_cast<size_t>(H5Sget_simple_extent_npoints(s)));
        ok = (H5Aread(a, H5T_NATIVE_LLONG, v.data()) >= 0);
        if (ok) out = v[0];
    }
    H5Sclose(s);
    H5Tclose(t);
    H5Aclose(a);
    return ok;
}

bool readAttrDouble(hid_t obj, const char* name, double& out)
{
    if (!hasAttr(obj, name)) return false;
    hid_t a = H5Aopen(obj, name, H5P_DEFAULT);
    if (a < 0) return false;
    hid_t t = H5Aget_type(a);
    hid_t s = H5Aget_space(a);
    const H5T_class_t c = H5Tget_class(t);
    bool ok = ((c == H5T_FLOAT || c == H5T_INTEGER) && H5Sget_simple_extent_npoints(s) >= 1);
    if (ok) {
        std::vector<double> v(static_cast<size_t>(H5Sget_simple_extent_npoints(s)));
        ok = (H5Aread(a, H5T_NATIVE_DOUBLE, v.data()) >= 0);
        if (ok) out = v[0];
    }
    H5Sclose(s);
    H5Tclose(t);
    H5Aclose(a);
    return ok;
}

struct DSInfo {
    bool exists = false;
    bool isDataset = false;
    hid_t type = -1;
    std::vector<hsize_t> dims;
    std::vector<int> filters;
};

DSInfo probeDS(hid_t grp, const char* name)
{
    DSInfo d;
    if (H5Lexists(grp, name, H5P_DEFAULT) <= 0) return d;
    d.exists = true;
    H5O_info2_t oi;
    if (H5Oget_info_by_name3(grp, name, &oi, H5O_INFO_BASIC, H5P_DEFAULT) < 0 ||
        oi.type != H5O_TYPE_DATASET) {
        return d;
    }
    hid_t ds = H5Dopen2(grp, name, H5P_DEFAULT);
    if (ds < 0) return d;
    d.isDataset = true;
    d.type = H5Dget_type(ds);
    hid_t sp = H5Dget_space(ds);
    const int nd = H5Sget_simple_extent_ndims(sp);
    if (nd > 0) {
        d.dims.resize(static_cast<size_t>(nd));
        H5Sget_simple_extent_dims(sp, d.dims.data(), NULL);
    }
    hid_t dcpl = H5Dget_create_plist(ds);
    const int nf = H5Pget_nfilters(dcpl);
    for (int i = 0; i < nf; ++i) {
        unsigned flags = 0;
        size_t cdN = 0;
        H5Z_filter_t fid = H5Pget_filter2(dcpl, static_cast<unsigned>(i), &flags, &cdN, NULL, 0, NULL, NULL);
        d.filters.push_back(static_cast<int>(fid));
    }
    H5Pclose(dcpl);
    H5Sclose(sp);
    H5Dclose(ds);
    return d;
}

template <typename T>
bool readDS(hid_t grp, const char* name, hid_t memType, std::vector<T>& out, size_t n)
{
    out.resize(n);
    if (n == 0) return true;
    hid_t ds = H5Dopen2(grp, name, H5P_DEFAULT);
    if (ds < 0) return false;
    herr_t st = H5Dread(ds, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
    H5Dclose(ds);
    return st >= 0;
}

bool checkFiltersAllowed(const DSInfo& d)
{
    for (int fid : d.filters) {
        // 1 = deflate, 2 = shuffle, 3 = fletcher32 (h5wasm-safe set)
        if (fid != 1 && fid != 2 && fid != 3) return false;
    }
    return true;
}

bool isValidUuid4(const std::string& s)
{
    static const std::regex re(
        "^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$");
    return std::regex_match(s, re);
}

void makeRunId(std::string& id, std::string& scope)
{
    const char* v = std::getenv("LADRUNO_RUN_ID");
    if (v && *v) {
        id = v;
        scope = "user";
        return;
    }
    std::stringstream ss;
    ss << "proc-" << std::hex
       << static_cast<unsigned long long>(std::chrono::system_clock::now().time_since_epoch().count())
       << "-" << static_cast<unsigned long long>(std::random_device{}());
    id = ss.str();
    scope = "process";
}

// Create an extensible chunked dataset with shape [0, d1, d2...] and maxdims [UNLIMITED, d1, d2...].
hid_t createExtensibleDS(hid_t loc,
                         const char* name,
                         hid_t fileType,
                         int rank,
                         const hsize_t* fixedTail,
                         hsize_t chunkT,
                         int compress)
{
    hsize_t dims[4] = {0, 0, 0, 0};
    hsize_t maxDims[4] = {H5S_UNLIMITED, 0, 0, 0};
    hsize_t chunkDims[4] = {std::max<hsize_t>(1, chunkT), 0, 0, 0};
    for (int i = 1; i < rank; ++i) {
        dims[i] = fixedTail[i - 1];
        maxDims[i] = fixedTail[i - 1];
        chunkDims[i] = std::max<hsize_t>(1, fixedTail[i - 1]);
    }
    hid_t sp = H5Screate_simple(rank, dims, maxDims);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(dcpl, rank, chunkDims);
    if (compress > 0) {
        H5Pset_shuffle(dcpl);
        H5Pset_deflate(dcpl, static_cast<unsigned>(std::min(compress, 9)));
    }
    hid_t ds = H5Dcreate2(loc, name, fileType, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    H5Pclose(dcpl);
    H5Sclose(sp);
    return ds;
}

// Append one slab along axis 0 to an extensible dataset.
int appendSlab(hid_t ds,
               hid_t memType,
               int rank,
               const hsize_t* fixedTail,
               hsize_t curT,
               const void* data)
{
    hsize_t newDims[4] = {curT + 1, 0, 0, 0};
    hsize_t start[4] = {curT, 0, 0, 0};
    hsize_t count[4] = {1, 0, 0, 0};
    for (int i = 1; i < rank; ++i) {
        newDims[i] = fixedTail[i - 1];
        count[i] = fixedTail[i - 1];
    }
    if (H5Dset_extent(ds, newDims) < 0) return -1;
    // If any trailing dimension is 0 (e.g. ni == 0), extent update alone is sufficient.
    for (int i = 1; i < rank; ++i) {
        if (fixedTail[i - 1] == 0) return 0;
    }
    hid_t fsp = H5Dget_space(ds);
    if (H5Sselect_hyperslab(fsp, H5S_SELECT_SET, start, NULL, count, NULL) < 0) {
        H5Sclose(fsp);
        return -1;
    }
    hid_t msp = H5Screate_simple(rank, count, NULL);
    herr_t st = H5Dwrite(ds, memType, msp, fsp, H5P_DEFAULT, data);
    H5Sclose(msp);
    H5Sclose(fsp);
    return (st >= 0) ? 0 : -1;
}

// Write a static (fixed-size) chunked/compressed dataset (shuffle+deflate if compress > 0 and n > 0).
bool writeStaticDS(hid_t loc,
                   const char* name,
                   hid_t fileType,
                   hid_t memType,
                   int rank,
                   const hsize_t* dims,
                   const void* data,
                   int compress)
{
    hsize_t total = 1;
    for (int i = 0; i < rank; ++i) total *= dims[i];
    hid_t sp = H5Screate_simple(rank, dims, NULL);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (compress > 0 && total > 0) {
        hsize_t cdims[4];
        for (int i = 0; i < rank; ++i) cdims[i] = std::max<hsize_t>(1, dims[i]);
        H5Pset_chunk(dcpl, rank, cdims);
        H5Pset_shuffle(dcpl);
        H5Pset_deflate(dcpl, static_cast<unsigned>(std::min(compress, 9)));
    }
    hid_t ds = H5Dcreate2(loc, name, fileType, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    H5Pclose(dcpl);
    H5Sclose(sp);
    if (ds < 0) return false;
    bool ok = true;
    if (total > 0) {
        ok = (H5Dwrite(ds, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
    }
    H5Dclose(ds);
    return ok;
}

}  // namespace

// ---------------------------------------------------------------------------
// Contract 1 Reader (`<stem>.aem.h5`)
// ---------------------------------------------------------------------------

int readAEMModel2D(const std::string& path,
                   AEMModel2D& out,
                   std::vector<std::string>& problems)
{
    problems.clear();
    out = AEMModel2D();
    out.path = path;

    auto err = [&](const std::string& msg) { problems.push_back(msg); };

    QuietH5 quiet;
    hid_t f = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) {
        err("C1-OPEN: cannot open '" + path + "' as an HDF5 file");
        return -1;
    }

    // Root string attributes
    std::string fmt;
    if (!readAttrStr(f, "FORMAT", fmt)) err("C1-REQ: root attribute FORMAT missing");
    else if (fmt != "ladruno-aem-model") err("C1-FMT: FORMAT '" + fmt + "' != 'ladruno-aem-model'");

    if (!readAttrStr(f, "GENERATOR", out.generator)) err("C1-REQ: root attribute GENERATOR missing");
    else if (out.generator.empty()) err("C1-GEN: GENERATOR is empty");

    if (!readAttrStr(f, "SET_ID", out.setId)) err("C1-REQ: root attribute SET_ID missing");
    else if (!isValidUuid4(out.setId)) err("C1-SETID: SET_ID is not a canonical uuid4");

    if (!readAttrStr(f, "UNIT_LENGTH", out.unitLength)) err("C1-REQ: root attribute UNIT_LENGTH missing");
    else if (out.unitLength.empty()) err("C1-UNIT: UNIT_LENGTH is empty");

    if (!readAttrStr(f, "UNIT_FORCE", out.unitForce)) err("C1-REQ: root attribute UNIT_FORCE missing");
    else if (out.unitForce.empty()) err("C1-UNIT: UNIT_FORCE is empty");

    if (!readAttrStr(f, "UNIT_TIME", out.unitTime)) err("C1-REQ: root attribute UNIT_TIME missing");
    else if (out.unitTime.empty()) err("C1-UNIT: UNIT_TIME is empty");

    if (hasAttr(f, "UNIT_SYSTEM")) {
        if (!readAttrStr(f, "UNIT_SYSTEM", out.unitSystem) || out.unitSystem.empty()) {
            err("C1-UNIT: UNIT_SYSTEM must be a non-empty string when present");
        }
    }

    // Root integer attributes
    long long fver = -1, ndmLL = 0, nbLL = -1, niLL = -1;
    size_t wVer = 0, wNdm = 0, wNb = 0, wNi = 0;
    if (!readAttrInt64(f, "FORMAT_VERSION", fver, wVer)) err("C1-REQ: root attribute FORMAT_VERSION missing");
    else {
        if (wVer != 4) err("C1-DTYPE: FORMAT_VERSION must be int32");
        if (fver != 1) err("C1-VER: FORMAT_VERSION must be 1");
    }

    if (!readAttrInt64(f, "NDM", ndmLL, wNdm)) err("C1-REQ: root attribute NDM missing");
    else {
        if (wNdm != 4) err("C1-DTYPE: NDM must be int32");
        if (ndmLL != 2 && ndmLL != 3) err("C1-NDM: NDM must be 2 or 3");
    }
    out.ndm = static_cast<int>(ndmLL);
    if (out.ndm != 2) {
        if (out.ndm == 3) err("C1-NDM: Mode-F 2D engine supports NDM=2 only (got NDM=3)");
        H5Fclose(f);
        return -1;
    }

    if (!readAttrInt64(f, "NUM_BLOCKS", nbLL, wNb)) err("C1-REQ: root attribute NUM_BLOCKS missing");
    else {
        if (wNb != 8) err("C1-DTYPE: NUM_BLOCKS must be int64");
        if (nbLL < 1) err("C1-N: NUM_BLOCKS must be >= 1");
    }

    if (!readAttrInt64(f, "NUM_INTERFACES", niLL, wNi)) err("C1-REQ: root attribute NUM_INTERFACES missing");
    else {
        if (wNi != 8) err("C1-DTYPE: NUM_INTERFACES must be int64");
        if (niLL < 0) err("C1-N: NUM_INTERFACES must be >= 0");
    }

    if (!readAttrDouble(f, "PLANE_STRAIN_THICKNESS", out.planeStrainThickness) ||
        !std::isfinite(out.planeStrainThickness) || !(out.planeStrainThickness > 0.0)) {
        err("C1-THK: PLANE_STRAIN_THICKNESS must be finite and > 0 when NDM = 2");
    }

    // ---- BLOCKS group ------------------------------------------------------
    if (H5Lexists(f, "BLOCKS", H5P_DEFAULT) <= 0) {
        err("C1-REQ: group BLOCKS missing");
        H5Fclose(f);
        return -1;
    }
    hid_t bg = H5Gopen2(f, "BLOCKS", H5P_DEFAULT);

    const size_t nb = (nbLL > 0) ? static_cast<size_t>(nbLL) : 0;
    auto check1D = [&](hid_t g, const char* nm, char kind, size_t sz, size_t rows, const char* ctx) -> bool {
        DSInfo d = probeDS(g, nm);
        if (!d.exists) { err(std::string("C1-REQ: ") + ctx + "/" + nm + " missing"); return false; }
        if (!d.isDataset) { err(std::string("C1-SHAPE: ") + ctx + "/" + nm + " is not a dataset"); return false; }
        bool ok = true;
        if (!typeIs(d.type, kind, sz)) { err(std::string("C1-DTYPE: ") + ctx + "/" + nm + " wrong dtype"); ok = false; }
        if (d.dims.size() != 1 || d.dims[0] != rows) { err(std::string("C1-SHAPE: ") + ctx + "/" + nm + " wrong shape"); ok = false; }
        if (!checkFiltersAllowed(d)) { err(std::string("C1-FILTER: ") + ctx + "/" + nm + " disallowed filter"); ok = false; }
        if (d.type >= 0) H5Tclose(d.type);
        return ok;
    };
    auto check2D = [&](hid_t g, const char* nm, char kind, size_t sz, size_t rows, size_t cols, const char* ctx) -> bool {
        DSInfo d = probeDS(g, nm);
        if (!d.exists) { err(std::string("C1-REQ: ") + ctx + "/" + nm + " missing"); return false; }
        if (!d.isDataset) { err(std::string("C1-SHAPE: ") + ctx + "/" + nm + " is not a dataset"); return false; }
        bool ok = true;
        if (!typeIs(d.type, kind, sz)) { err(std::string("C1-DTYPE: ") + ctx + "/" + nm + " wrong dtype"); ok = false; }
        if (d.dims.size() != 2 || d.dims[0] != rows || d.dims[1] != cols) {
            err(std::string("C1-SHAPE: ") + ctx + "/" + nm + " wrong shape");
            ok = false;
        }
        if (!checkFiltersAllowed(d)) { err(std::string("C1-FILTER: ") + ctx + "/" + nm + " disallowed filter"); ok = false; }
        if (d.type >= 0) H5Tclose(d.type);
        return ok;
    };

    bool bOk = (nb >= 1);
    bOk = check1D(bg, "ID", 'i', 4, nb, "BLOCKS") && bOk;
    bOk = check2D(bg, "CENTROID", 'f', 8, nb, 2, "BLOCKS") && bOk;
    bOk = check1D(bg, "MASS", 'f', 8, nb, "BLOCKS") && bOk;
    bOk = check1D(bg, "INERTIA", 'f', 8, nb, "BLOCKS") && bOk;
    bOk = check1D(bg, "THICKNESS", 'f', 8, nb, "BLOCKS") && bOk;
    bOk = check2D(bg, "FIXED_DOFS", 'u', 1, nb, 3, "BLOCKS") && bOk;
    bOk = check2D(bg, "CONTACT_PROPS", 'f', 8, nb, 4, "BLOCKS") && bOk;
    bOk = check1D(bg, "VERTEX_OFFSETS", 'i', 8, nb + 1, "BLOCKS") && bOk;

    size_t nVertsTot = 0;
    {
        DSInfo dv = probeDS(bg, "VERTICES");
        if (!dv.exists) { err("C1-REQ: BLOCKS/VERTICES missing"); bOk = false; }
        else if (!dv.isDataset) { err("C1-SHAPE: BLOCKS/VERTICES is not a dataset"); bOk = false; }
        else {
            if (!typeIs(dv.type, 'f', 8)) { err("C1-DTYPE: BLOCKS/VERTICES wrong dtype"); bOk = false; }
            if (dv.dims.size() != 2 || dv.dims[1] != 2) { err("C1-SHAPE: BLOCKS/VERTICES wrong shape"); bOk = false; }
            else nVertsTot = static_cast<size_t>(dv.dims[0]);
            if (!checkFiltersAllowed(dv)) { err("C1-FILTER: BLOCKS/VERTICES disallowed filter"); bOk = false; }
            if (dv.type >= 0) H5Tclose(dv.type);
        }
    }

    if (bOk) {
        std::vector<int32_t> ids;
        std::vector<long long> vOffs;
        std::vector<double> cent, mass, inert, thk, cprops, verts;
        std::vector<uint8_t> fix;
        readDS(bg, "ID", H5T_NATIVE_INT32, ids, nb);
        readDS(bg, "CENTROID", H5T_NATIVE_DOUBLE, cent, nb * 2);
        readDS(bg, "MASS", H5T_NATIVE_DOUBLE, mass, nb);
        readDS(bg, "INERTIA", H5T_NATIVE_DOUBLE, inert, nb);
        readDS(bg, "THICKNESS", H5T_NATIVE_DOUBLE, thk, nb);
        readDS(bg, "FIXED_DOFS", H5T_NATIVE_UINT8, fix, nb * 3);
        readDS(bg, "CONTACT_PROPS", H5T_NATIVE_DOUBLE, cprops, nb * 4);
        readDS(bg, "VERTEX_OFFSETS", H5T_NATIVE_LLONG, vOffs, nb + 1);
        readDS(bg, "VERTICES", H5T_NATIVE_DOUBLE, verts, nVertsTot * 2);

        for (size_t i = 0; i < nb; ++i) {
            if (ids[i] < 0) { err("C1-ID: BLOCKS/ID outside [0, 2^31-1]"); break; }
            if (i > 0 && ids[i] <= ids[i - 1]) { err("C1-ID: BLOCKS/ID not strictly increasing"); break; }
        }
        auto allFinite = [](const std::vector<double>& v) {
            for (double x : v) if (!std::isfinite(x)) return false;
            return true;
        };
        if (!allFinite(cent) || !allFinite(mass) || !allFinite(inert) ||
            !allFinite(thk) || !allFinite(cprops) || !allFinite(verts)) {
            err("C1-FINITE: BLOCKS contains non-finite values");
        }
        for (size_t i = 0; i < nb; ++i) {
            if (!(mass[i] > 0.0) || !(inert[i] > 0.0) || !(thk[i] > 0.0)) {
                err("C1-POS: BLOCKS MASS/INERTIA/THICKNESS must be > 0");
                break;
            }
            if (!(cprops[4 * i + 0] > 0.0) || !(cprops[4 * i + 1] >= 0.0) ||
                !(cprops[4 * i + 2] >= 0.0) || !(cprops[4 * i + 3] >= 1.0)) {
                err("C1-POS: BLOCKS CONTACT_PROPS invalid");
                break;
            }
            for (int d = 0; d < 3; ++d) {
                if (fix[3 * i + d] > 1) {
                    err("C1-POS: BLOCKS FIXED_DOFS entries must be 0 or 1");
                    break;
                }
            }
        }
        bool vertsOk = (vOffs[0] == 0 && static_cast<size_t>(vOffs[nb]) == nVertsTot);
        for (size_t i = 0; i < nb && vertsOk; ++i) {
            if (vOffs[i + 1] - vOffs[i] < 3) vertsOk = false;
        }
        if (!vertsOk) {
            err("C1-VERTS: BLOCKS VERTEX_OFFSETS must start at 0, have >= 3 verts/block, and end at len(VERTICES)");
        } else {
            out.blocks.resize(nb);
            for (size_t i = 0; i < nb; ++i) {
                BlockSpec2D& b = out.blocks[i];
                b.id = ids[i];
                b.centroid[0] = cent[2 * i + 0];
                b.centroid[1] = cent[2 * i + 1];
                b.mass = mass[i];
                b.iz = inert[i];
                b.thickness = thk[i];
                b.E = cprops[4 * i + 0];
                b.G = cprops[4 * i + 1];
                b.mu = cprops[4 * i + 2];
                b.reboundN = cprops[4 * i + 3];
                b.fixed[0] = fix[3 * i + 0];
                b.fixed[1] = fix[3 * i + 1];
                b.fixed[2] = fix[3 * i + 2];
                const size_t v0 = static_cast<size_t>(vOffs[i]);
                const size_t v1 = static_cast<size_t>(vOffs[i + 1]);
                b.worldVerts.assign(verts.begin() + 2 * v0, verts.begin() + 2 * v1);
            }
        }
    }
    H5Gclose(bg);

    // ---- INTERFACES group --------------------------------------------------
    if (H5Lexists(f, "INTERFACES", H5P_DEFAULT) <= 0) {
        err("C1-REQ: group INTERFACES missing");
        H5Fclose(f);
        return -1;
    }
    hid_t ig = H5Gopen2(f, "INTERFACES", H5P_DEFAULT);
    const size_t ni = (niLL > 0) ? static_cast<size_t>(niLL) : 0;

    bool iOk = (niLL >= 0);
    iOk = check2D(ig, "BLOCK_PAIRS", 'i', 4, ni, 2, "INTERFACES") && iOk;
    iOk = check2D(ig, "FACE_SEGMENTS", 'f', 8, ni, 4, "INTERFACES") && iOk;
    iOk = check1D(ig, "NUM_SPRINGS", 'i', 4, ni, "INTERFACES") && iOk;
    iOk = check1D(ig, "MAT_KIND", 'i', 4, ni, "INTERFACES") && iOk;
    size_t nMatCols = 14;
    {
        DSInfo dm = probeDS(ig, "MAT_PARAMS");
        if (!dm.exists) { err("C1-REQ: INTERFACES/MAT_PARAMS missing"); iOk = false; }
        else if (!dm.isDataset) { err("C1-SHAPE: INTERFACES/MAT_PARAMS is not a dataset"); iOk = false; }
        else {
            if (!typeIs(dm.type, 'f', 8)) { err("C1-DTYPE: INTERFACES/MAT_PARAMS wrong dtype"); iOk = false; }
            if (dm.dims.size() != 2 || dm.dims[0] != ni || (dm.dims[1] != 12 && dm.dims[1] != 14)) {
                err("C1-SHAPE: INTERFACES/MAT_PARAMS wrong shape (expected 12 or 14 columns)");
                iOk = false;
            } else {
                nMatCols = static_cast<size_t>(dm.dims[1]);
            }
            if (!checkFiltersAllowed(dm)) { err("C1-FILTER: INTERFACES/MAT_PARAMS disallowed filter"); iOk = false; }
            if (dm.type >= 0) H5Tclose(dm.type);
        }
    }
    iOk = check1D(ig, "FLAGS", 'u', 4, ni, "INTERFACES") && iOk;

    if (iOk && ni > 0) {
        std::vector<int32_t> pairs;
        std::vector<double> segs, mparams;
        std::vector<int> nsp, mkind;
        std::vector<uint32_t> flags;
        readDS(ig, "BLOCK_PAIRS", H5T_NATIVE_INT32, pairs, ni * 2);
        readDS(ig, "FACE_SEGMENTS", H5T_NATIVE_DOUBLE, segs, ni * 4);
        readDS(ig, "NUM_SPRINGS", H5T_NATIVE_INT, nsp, ni);
        readDS(ig, "MAT_KIND", H5T_NATIVE_INT, mkind, ni);
        readDS(ig, "MAT_PARAMS", H5T_NATIVE_DOUBLE, mparams, ni * nMatCols);
        readDS(ig, "FLAGS", H5T_NATIVE_UINT32, flags, ni);

        for (double x : segs) if (!std::isfinite(x)) { err("C1-FINITE: INTERFACES/FACE_SEGMENTS non-finite"); break; }
        for (double x : mparams) if (!std::isfinite(x)) { err("C1-FINITE: INTERFACES/MAT_PARAMS non-finite"); break; }

        out.interfaces.resize(ni);
        for (size_t i = 0; i < ni; ++i) {
            const long long bi = pairs[2 * i + 0];
            const long long bj = pairs[2 * i + 1];
            if (bi < 0 || bi >= nbLL || bj < 0 || bj >= nbLL || bi == bj) {
                err("C1-IFACE: BLOCK_PAIRS contains invalid or self-referencing block index");
                break;
            }
            if (nsp[i] < 1) { err("C1-IFACE: NUM_SPRINGS must be >= 1"); break; }
            if (mkind[i] != 0 && mkind[i] != 1) { err("C1-IFACE: MAT_KIND must be 0 or 1"); break; }
            const double* mp = &mparams[nMatCols * i];
            if (!(mp[0] > 0.0) || !(mp[1] >= 0.0)) { err("C1-IFACE: MAT_PARAMS need E > 0, G >= 0"); break; }
            const double gfVal = (nMatCols == 14) ? mp[12] : 0.0;
            const double wSepVal = (nMatCols == 14) ? mp[13] : 0.0;
            if (!(gfVal >= 0.0) || !(wSepVal >= 0.0)) {
                err("C1-IFACE: MAT_PARAMS need Gf (col 12) >= 0 and w_sep (col 13) >= 0");
                break;
            }
            if ((flags[i] & ~3U) != 0U) { err("C1-IFACE: FLAGS has unsupported bits set"); break; }

            InterfaceSpec2D& ifc = out.interfaces[i];
            ifc.bi = static_cast<int>(bi);
            ifc.bj = static_cast<int>(bj);
            ifc.p0[0] = segs[4 * i + 0];
            ifc.p0[1] = segs[4 * i + 1];
            ifc.p1[0] = segs[4 * i + 2];
            ifc.p1[1] = segs[4 * i + 3];
            ifc.nSprings = nsp[i];
            ifc.mat.kind = mkind[i];
            ifc.mat.E = mp[0];
            ifc.mat.G = mp[1];
            ifc.mat.ft = mp[2];
            ifc.mat.fc = mp[3];
            ifc.mat.eps_c0 = mp[4];
            ifc.mat.eps_cu = mp[5];
            ifc.mat.tau0 = mp[6];
            ifc.mat.mu = mp[7];
            ifc.mat.res_shear_factor = mp[8];
            ifc.mat.eps_sep = mp[9];
            ifc.mat.min_stiff_factor = mp[10];
            ifc.mat.tension_softening_eps = mp[11];
            ifc.mat.Gf = gfVal;
            ifc.mat.w_sep = wSepVal;
            ifc.shearLocking = ((flags[i] & 1U) != 0U);
            ifc.cutRebarOnSep = ((flags[i] & 2U) != 0U);
        }

        // Optional REBARS subgroup
        if (H5Lexists(ig, "REBARS", H5P_DEFAULT) > 0) {
            hid_t rg = H5Gopen2(ig, "REBARS", H5P_DEFAULT);
            DSInfo di = probeDS(rg, "IFACE_IDX");
            size_t nr = 0;
            bool rOk = true;
            if (!di.exists || !di.isDataset || !typeIs(di.type, 'i', 4) || di.dims.size() != 1) {
                err("C1-REBAR: INTERFACES/REBARS/IFACE_IDX missing or bad dtype/shape");
                rOk = false;
            } else {
                nr = static_cast<size_t>(di.dims[0]);
                if (!checkFiltersAllowed(di)) { err("C1-FILTER: INTERFACES/REBARS/IFACE_IDX disallowed filter"); rOk = false; }
            }
            if (di.type >= 0) H5Tclose(di.type);
            if (rOk) {
                rOk = check2D(rg, "GEOM", 'f', 8, nr, 5, "INTERFACES/REBARS") && rOk;
                rOk = check2D(rg, "MAT_PARAMS", 'f', 8, nr, 8, "INTERFACES/REBARS") && rOk;
            }
            if (rOk && nr > 0) {
                std::vector<int32_t> rIdx;
                std::vector<double> rGeom, rMat;
                readDS(rg, "IFACE_IDX", H5T_NATIVE_INT32, rIdx, nr);
                readDS(rg, "GEOM", H5T_NATIVE_DOUBLE, rGeom, nr * 5);
                readDS(rg, "MAT_PARAMS", H5T_NATIVE_DOUBLE, rMat, nr * 8);
                for (size_t r = 0; r < nr; ++r) {
                    if (rIdx[r] < 0 || rIdx[r] >= niLL) { err("C1-REBAR: IFACE_IDX out of range"); break; }
                    const double* g = &rGeom[5 * r];
                    const double* m = &rMat[8 * r];
                    if (!std::isfinite(g[0]) || !std::isfinite(g[1]) || !(g[2] > 0.0) ||
                        !(std::hypot(g[3], g[4]) > 0.0) || !(m[0] > 0.0)) {
                        err("C1-REBAR: invalid rebar geometry or material parameters");
                        break;
                    }
                    RebarSpec2D rb;
                    rb.pt[0] = g[0]; rb.pt[1] = g[1]; rb.area = g[2];
                    rb.axis[0] = g[3]; rb.axis[1] = g[4];
                    rb.mat.Es = m[0]; rb.mat.Gs = m[1]; rb.mat.fy = m[2]; rb.mat.fu = m[3];
                    rb.mat.hardening = m[4]; rb.mat.eps_u = m[5];
                    rb.mat.shear_weight = m[6]; rb.mat.softening_factor = m[7];
                    out.interfaces[static_cast<size_t>(rIdx[r])].rebars.push_back(rb);
                }
            }
            H5Gclose(rg);
        }
    }

    H5Gclose(ig);
    H5Fclose(f);
    return problems.empty() ? 0 : -1;
}

int readAEMBlocksModel(const std::string& path,
                       AEMBlocksModel& out,
                       std::vector<std::string>& problems)
{
    problems.clear();
    out = AEMBlocksModel();
    out.path = path;

    auto err = [&](const std::string& msg) { problems.push_back(msg); };

    QuietH5 quiet;
    hid_t f = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) {
        err("C1-OPEN: cannot open '" + path + "' as an HDF5 file");
        return -1;
    }

    std::string fmt;
    if (!readAttrStr(f, "FORMAT", fmt)) err("C1-REQ: root attribute FORMAT missing");
    else if (fmt != "ladruno-aem-model") err("C1-FMT: FORMAT '" + fmt + "' != 'ladruno-aem-model'");

    if (!readAttrStr(f, "GENERATOR", out.generator)) err("C1-REQ: root attribute GENERATOR missing");
    else if (out.generator.empty()) err("C1-GEN: GENERATOR is empty");

    if (!readAttrStr(f, "SET_ID", out.setId)) err("C1-REQ: root attribute SET_ID missing");
    else if (!isValidUuid4(out.setId)) err("C1-SETID: SET_ID is not a canonical uuid4");

    if (!readAttrStr(f, "UNIT_LENGTH", out.unitLength)) err("C1-REQ: root attribute UNIT_LENGTH missing");
    else if (out.unitLength.empty()) err("C1-UNIT: UNIT_LENGTH is empty");

    if (!readAttrStr(f, "UNIT_FORCE", out.unitForce)) err("C1-REQ: root attribute UNIT_FORCE missing");
    else if (out.unitForce.empty()) err("C1-UNIT: UNIT_FORCE is empty");

    if (!readAttrStr(f, "UNIT_TIME", out.unitTime)) err("C1-REQ: root attribute UNIT_TIME missing");
    else if (out.unitTime.empty()) err("C1-UNIT: UNIT_TIME is empty");

    if (hasAttr(f, "UNIT_SYSTEM")) {
        if (!readAttrStr(f, "UNIT_SYSTEM", out.unitSystem) || out.unitSystem.empty()) {
            err("C1-UNIT: UNIT_SYSTEM must be a non-empty string when present");
        }
    }

    long long fver = -1, ndmLL = 0, nbLL = -1;
    size_t wVer = 0, wNdm = 0, wNb = 0;
    if (!readAttrInt64(f, "FORMAT_VERSION", fver, wVer)) err("C1-REQ: root attribute FORMAT_VERSION missing");
    else {
        if (wVer != 4) err("C1-DTYPE: FORMAT_VERSION must be int32");
        if (fver != 1) err("C1-VER: FORMAT_VERSION must be 1");
    }

    if (!readAttrInt64(f, "NDM", ndmLL, wNdm)) err("C1-REQ: root attribute NDM missing");
    else {
        if (wNdm != 4) err("C1-DTYPE: NDM must be int32");
        if (ndmLL != 2 && ndmLL != 3) err("C1-NDM: NDM must be 2 or 3");
    }
    out.ndm = static_cast<int>(ndmLL);

    if (!readAttrInt64(f, "NUM_BLOCKS", nbLL, wNb)) err("C1-REQ: root attribute NUM_BLOCKS missing");
    else {
        if (wNb != 8) err("C1-DTYPE: NUM_BLOCKS must be int64");
        if (nbLL < 1) err("C1-N: NUM_BLOCKS must be >= 1");
    }

    if (out.ndm == 2) {
        if (!readAttrDouble(f, "PLANE_STRAIN_THICKNESS", out.planeStrainThickness) ||
            !std::isfinite(out.planeStrainThickness) || !(out.planeStrainThickness > 0.0)) {
            err("C1-THK: PLANE_STRAIN_THICKNESS must be finite and > 0 when NDM = 2");
        }
    } else if (out.ndm == 3) {
        if (hasAttr(f, "PLANE_STRAIN_THICKNESS")) {
            err("C1-THK: PLANE_STRAIN_THICKNESS must be absent when NDM = 3");
        }
    } else {
        H5Fclose(f);
        return -1;
    }

    if (H5Lexists(f, "BLOCKS", H5P_DEFAULT) <= 0) {
        err("C1-REQ: group BLOCKS missing");
        H5Fclose(f);
        return -1;
    }
    hid_t bg = H5Gopen2(f, "BLOCKS", H5P_DEFAULT);
    const size_t nb = (nbLL > 0) ? static_cast<size_t>(nbLL) : 0;
    const size_t nd = static_cast<size_t>(out.ndm);

    auto check1D = [&](hid_t g, const char* nm, char kind, size_t sz, size_t rows) -> bool {
        DSInfo d = probeDS(g, nm);
        if (!d.exists) { err(std::string("C1-REQ: BLOCKS/") + nm + " missing"); return false; }
        if (!d.isDataset) { err(std::string("C1-SHAPE: BLOCKS/") + nm + " is not a dataset"); return false; }
        bool ok = true;
        if (!typeIs(d.type, kind, sz)) { err(std::string("C1-DTYPE: BLOCKS/") + nm + " wrong dtype"); ok = false; }
        if (d.dims.size() != 1 || d.dims[0] != rows) { err(std::string("C1-SHAPE: BLOCKS/") + nm + " wrong shape"); ok = false; }
        if (!checkFiltersAllowed(d)) { err(std::string("C1-FILTER: BLOCKS/") + nm + " disallowed filter"); ok = false; }
        if (d.type >= 0) H5Tclose(d.type);
        return ok;
    };
    auto check2D = [&](hid_t g, const char* nm, char kind, size_t sz, size_t rows, size_t cols) -> bool {
        DSInfo d = probeDS(g, nm);
        if (!d.exists) { err(std::string("C1-REQ: BLOCKS/") + nm + " missing"); return false; }
        if (!d.isDataset) { err(std::string("C1-SHAPE: BLOCKS/") + nm + " is not a dataset"); return false; }
        bool ok = true;
        if (!typeIs(d.type, kind, sz)) { err(std::string("C1-DTYPE: BLOCKS/") + nm + " wrong dtype"); ok = false; }
        if (d.dims.size() != 2 || d.dims[0] != rows || d.dims[1] != cols) {
            err(std::string("C1-SHAPE: BLOCKS/") + nm + " wrong shape");
            ok = false;
        }
        if (!checkFiltersAllowed(d)) { err(std::string("C1-FILTER: BLOCKS/") + nm + " disallowed filter"); ok = false; }
        if (d.type >= 0) H5Tclose(d.type);
        return ok;
    };

    bool bOk = (nb >= 1);
    bOk = check1D(bg, "ID", 'i', 4, nb) && bOk;
    bOk = check2D(bg, "CENTROID", 'f', 8, nb, nd) && bOk;
    bOk = check1D(bg, "MASS", 'f', 8, nb) && bOk;
    if (out.ndm == 2) {
        bOk = check1D(bg, "INERTIA", 'f', 8, nb) && bOk;
        bOk = check1D(bg, "THICKNESS", 'f', 8, nb) && bOk;
    } else {
        bOk = check2D(bg, "INERTIA", 'f', 8, nb, 3) && bOk;
    }
    bOk = check1D(bg, "VERTEX_OFFSETS", 'i', 8, nb + 1) && bOk;

    size_t nVertsTot = 0;
    {
        DSInfo dv = probeDS(bg, "VERTICES");
        if (!dv.exists) { err("C1-REQ: BLOCKS/VERTICES missing"); bOk = false; }
        else if (!dv.isDataset) { err("C1-SHAPE: BLOCKS/VERTICES is not a dataset"); bOk = false; }
        else {
            if (!typeIs(dv.type, 'f', 8)) { err("C1-DTYPE: BLOCKS/VERTICES wrong dtype"); bOk = false; }
            if (dv.dims.size() != 2 || dv.dims[1] != nd) { err("C1-SHAPE: BLOCKS/VERTICES wrong shape"); bOk = false; }
            else nVertsTot = static_cast<size_t>(dv.dims[0]);
            if (!checkFiltersAllowed(dv)) { err("C1-FILTER: BLOCKS/VERTICES disallowed filter"); bOk = false; }
            if (dv.type >= 0) H5Tclose(dv.type);
        }
    }

    if (bOk) {
        std::vector<int32_t> ids;
        std::vector<long long> vOffs;
        std::vector<double> cent, mass, inert, thk, verts;
        readDS(bg, "ID", H5T_NATIVE_INT32, ids, nb);
        readDS(bg, "CENTROID", H5T_NATIVE_DOUBLE, cent, nb * nd);
        readDS(bg, "MASS", H5T_NATIVE_DOUBLE, mass, nb);
        readDS(bg, "INERTIA", H5T_NATIVE_DOUBLE, inert, nb * (out.ndm == 2 ? 1 : 3));
        if (out.ndm == 2) readDS(bg, "THICKNESS", H5T_NATIVE_DOUBLE, thk, nb);
        readDS(bg, "VERTEX_OFFSETS", H5T_NATIVE_LLONG, vOffs, nb + 1);
        readDS(bg, "VERTICES", H5T_NATIVE_DOUBLE, verts, nVertsTot * nd);

        for (size_t i = 0; i < nb; ++i) {
            if (ids[i] < 0) { err("C1-ID: BLOCKS/ID outside [0, 2^31-1]"); break; }
            if (i > 0 && ids[i] <= ids[i - 1]) { err("C1-ID: BLOCKS/ID not strictly increasing"); break; }
        }
        auto allFinite = [](const std::vector<double>& v) {
            for (double x : v) if (!std::isfinite(x)) return false;
            return true;
        };
        if (!allFinite(cent) || !allFinite(mass) || !allFinite(inert) ||
            (out.ndm == 2 && !allFinite(thk)) || !allFinite(verts)) {
            err("C1-FINITE: BLOCKS contains non-finite values");
        }
        for (size_t i = 0; i < nb; ++i) {
            if (!(mass[i] > 0.0)) { err("C1-POS: BLOCKS/MASS must be > 0"); break; }
            if (out.ndm == 2) {
                if (!(inert[i] > 0.0) || !(thk[i] > 0.0)) {
                    err("C1-POS: BLOCKS/INERTIA and THICKNESS must be > 0");
                    break;
                }
            } else {
                if (!(inert[3 * i + 0] > 0.0) || !(inert[3 * i + 1] > 0.0) || !(inert[3 * i + 2] > 0.0)) {
                    err("C1-POS: BLOCKS/INERTIA principal moments must be > 0");
                    break;
                }
            }
        }
        const long long minVerts = (out.ndm == 2) ? 3 : 4;
        bool vertsOk = (vOffs[0] == 0 && static_cast<size_t>(vOffs[nb]) == nVertsTot);
        for (size_t i = 0; i < nb && vertsOk; ++i) {
            if (vOffs[i + 1] - vOffs[i] < minVerts) vertsOk = false;
        }
        if (!vertsOk) {
            err("C1-VERTS: BLOCKS VERTEX_OFFSETS invalid");
        } else {
            out.blocks.resize(nb);
            for (size_t i = 0; i < nb; ++i) {
                BlockGeomSpec& b = out.blocks[i];
                b.id = ids[i];
                for (size_t d = 0; d < nd; ++d) b.centroid[d] = cent[nd * i + d];
                b.mass = mass[i];
                if (out.ndm == 2) {
                    b.inertia[0] = inert[i];
                    b.thickness = thk[i];
                } else {
                    b.inertia[0] = inert[3 * i + 0];
                    b.inertia[1] = inert[3 * i + 1];
                    b.inertia[2] = inert[3 * i + 2];
                }
                const size_t v0 = static_cast<size_t>(vOffs[i]);
                const size_t v1 = static_cast<size_t>(vOffs[i + 1]);
                b.localVerts.resize((v1 - v0) * nd);
                for (size_t v = v0; v < v1; ++v) {
                    for (size_t d = 0; d < nd; ++d) {
                        b.localVerts[(v - v0) * nd + d] = verts[v * nd + d] - b.centroid[d];
                    }
                }
            }
        }
    }

    H5Gclose(bg);
    H5Fclose(f);
    return problems.empty() ? 0 : -1;
}

// ---------------------------------------------------------------------------
// Contract 2 Writer (`.ladruno`, FORMAT_VERSION = 1, FORMAT_MINOR_VERSION = 3)
// ---------------------------------------------------------------------------

static const unsigned AEM_ROOT_LINKS = 1024;

struct AEMWriter::Impl {
    WriterConfig cfg;
    int ndm = 2;
    hid_t file = -1;
    hid_t gplist = -1;
    int nextStage = 0;
    bool stage = false;
    bool configured = false;
    bool swmr = false;
    bool created = false;
    void* guard = nullptr;
    std::chrono::steady_clock::time_point lastFlush;

    hsize_t nb = 0;
    hsize_t ni = 0;
    hsize_t T = 0;

    // ON_AEM_BLOCKS datasets
    hid_t dsBStep = -1;
    hid_t dsBTime = -1;
    hid_t dsDisp = -1;
    hid_t dsVel = -1;
    hid_t dsEnergy = -1;
    hid_t dsEnergyBal = -1;
    hid_t dsActCon = -1;
    // ON_AEM_INTERFACES datasets
    hid_t dsIStep = -1;
    hid_t dsITime = -1;
    hid_t dsDamage = -1;
    hid_t dsSep = -1;

    void closeStage() {
        auto closeD = [](hid_t& d) { if (d >= 0) { H5Dclose(d); d = -1; } };
        closeD(dsBStep); closeD(dsBTime); closeD(dsDisp); closeD(dsVel);
        closeD(dsEnergy); closeD(dsEnergyBal); closeD(dsActCon);
        closeD(dsIStep); closeD(dsITime); closeD(dsDamage); closeD(dsSep);
        stage = false;
        T = 0;
    }
};

AEMWriter::AEMWriter() : impl_(new Impl) {}
AEMWriter::~AEMWriter() { close(); delete impl_; }
bool AEMWriter::isConfigured(void) const { return impl_->configured; }
bool AEMWriter::isOpen(void) const { return impl_->file >= 0; }
bool AEMWriter::stageOpen(void) const { return impl_->stage; }
void AEMWriter::closeStage(void) { impl_->closeStage(); }
int AEMWriter::numOutputs(void) const { return static_cast<int>(impl_->T); }
const WriterConfig& AEMWriter::config(void) const { return impl_->cfg; }

int AEMWriter::open(const WriterConfig& cfg, int ndm, std::string& err)
{
    close();
    if (cfg.path.empty()) { err = "output path is required"; return -1; }
    if (cfg.every < 1) { err = "-every must be >= 1"; return -1; }
    if (ndm != 2 && ndm != 3) { err = "ndm must be 2 or 3"; return -1; }
    impl_->cfg = cfg;
    impl_->ndm = ndm;
    impl_->configured = true;
    return 0;
}

static int createAEMFile(AEMWriter::Impl* impl, std::string& err)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    h5w::plist::presizeLinks(fcpl, AEM_ROOT_LINKS, 20);
    impl->gplist = H5Pcreate(H5P_GROUP_CREATE);
    H5Pset_link_creation_order(impl->gplist, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    hid_t fapl = h5w::file::accessList();
    {
        QuietH5 quiet;
        impl->file = H5Fcreate(impl->cfg.path.c_str(), H5F_ACC_TRUNC, fcpl, fapl);
    }
    H5Pclose(fapl);
    H5Pclose(fcpl);
    if (impl->file < 0) {
        H5Pclose(impl->gplist);
        impl->gplist = -1;
        err = "cannot create '" + impl->cfg.path + "'";
        return -1;
    }
    impl->created = true;
    impl->guard = ladruno::guardlock::acquire(impl->cfg.path);

    hid_t info = H5Gcreate2(impl->file, "INFO", H5P_DEFAULT, impl->gplist, H5P_DEFAULT);
    h5w::attribute::write(info, "GENERATOR", std::string("Ladruno"));
    h5w::attribute::write(info, "FORMAT_VERSION", 1);
    h5w::attribute::write(info, "FORMAT_MINOR_VERSION", 3);
    h5w::attribute::write(info, "SOLVER_NAME", std::string("OpenSees"));
    std::vector<int> sv = {3, 5, 1};
    h5w::attribute::write(info, "SOLVER_VERSION", sv);
    h5w::attribute::write(info, "SPATIAL_DIM", impl->ndm);
    h5w::attribute::write(info, "STORED_PRECISION", std::string("f64"));
    h5w::attribute::write(info, "PARTITION_ID", 0);
    h5w::attribute::write(info, "PARTITIONED", 0);
    h5w::attribute::write(info, "NUM_PARTITIONS", 1);
    std::string rid, rscope;
    makeRunId(rid, rscope);
    h5w::attribute::write(info, "RUN_ID", rid);
    h5w::attribute::write(info, "RUN_ID_SCOPE", rscope);
    hid_t prov = H5Gcreate2(info, "PROVENANCE", H5P_DEFAULT, impl->gplist, H5P_DEFAULT);
    H5Gclose(prov);
    H5Gclose(info);
    impl->lastFlush = std::chrono::steady_clock::now();
    return 0;
}

static int reopenAEMFile(AEMWriter::Impl* impl, std::string& err)
{
    hid_t fapl = h5w::file::accessList();
    if (fapl < 0) { err = "cannot create file access list"; return -1; }
    {
        QuietH5 quiet;
        impl->file = H5Fopen(impl->cfg.path.c_str(), H5F_ACC_RDWR, fapl);
    }
    H5Pclose(fapl);
    if (impl->file < 0) {
        err = "cannot reopen '" + impl->cfg.path + "' for a new stage";
        return -1;
    }
    H5Fflush(impl->file, H5F_SCOPE_GLOBAL);
    return 0;
}

int AEMWriter::openStage(const LadrunoAEMPattern& pat, int step, double time, std::string& err)
{
    if (!impl_->configured) { err = "no output configured"; return -1; }
    if (impl_->file < 0) {
        if (!impl_->created) {
            if (createAEMFile(impl_, err) < 0) return -1;
        } else if (reopenAEMFile(impl_, err) < 0) {
            return -1;
        }
    }
    impl_->closeStage();
    if (impl_->swmr) {
        H5Fflush(impl_->file, H5F_SCOPE_GLOBAL);
        H5Fclose(impl_->file);
        impl_->file = -1;
        impl_->swmr = false;
        if (reopenAEMFile(impl_, err) < 0) return -1;
    }

    const auto& blks = pat.blocks();
    const auto& ifcs = pat.interfaces();
    impl_->nb = static_cast<hsize_t>(blks.size());
    impl_->ni = static_cast<hsize_t>(ifcs.size());
    const int ndm = impl_->ndm;
    const int cmp = impl_->cfg.compress;

    std::stringstream ss;
    ss << "MODEL_STAGE[" << impl_->nextStage << "]";
    const std::string sname = ss.str();
    hid_t st = H5Gcreate2(impl_->file, sname.c_str(), H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    if (st < 0) { err = "cannot create " + sname; return -1; }
    impl_->nextStage++;

    h5w::attribute::write(st, "STEP", step);
    h5w::attribute::write(st, "TIME", time);
    h5w::attribute::write(st, "KIND", std::string("transient"));
    h5w::attribute::write(st, "EMPTY_PARTITION", 1);

    hid_t model = H5Gcreate2(st, "MODEL", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    hid_t res = H5Gcreate2(st, "RESULTS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    for (const char* g : {"ON_NODES", "ON_ELEMENTS", "ON_DOMAIN", "ON_REGIONS"}) {
        H5Gclose(H5Gcreate2(res, g, H5P_DEFAULT, impl_->gplist, H5P_DEFAULT));
    }
    hid_t nodes = H5Gcreate2(model, "NODES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    const hsize_t dId[2] = {0, 1}, dCrd[2] = {0, static_cast<hsize_t>(ndm)};
    H5Dclose(h5w::dataset::createEmpty(nodes, "ID", H5T_STD_I32LE, 2, dId));
    H5Dclose(h5w::dataset::createEmpty(nodes, "COORDINATES", H5T_IEEE_F64LE, 2, dCrd));
    H5Gclose(nodes);
    H5Gclose(H5Gcreate2(model, "ELEMENTS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT));

    // ---- MODEL/AEM_BLOCKS --------------------------------------------------
    hid_t mb = H5Gcreate2(model, "AEM_BLOCKS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    std::vector<long long> bIds(blks.size()), vOffs(blks.size() + 1, 0);
    std::vector<double> bCent(blks.size() * 2), bMass(blks.size()), bIz(blks.size()), bThk(blks.size());
    std::vector<double> lVerts;
    for (size_t i = 0; i < blks.size(); ++i) {
        bIds[i] = blks[i].bid;
        bCent[2 * i + 0] = blks[i].centroid0[0];
        bCent[2 * i + 1] = blks[i].centroid0[1];
        bMass[i] = blks[i].mass;
        bIz[i] = blks[i].iz;
        bThk[i] = blks[i].thickness;
        lVerts.insert(lVerts.end(), blks[i].localVerts.begin(), blks[i].localVerts.end());
        vOffs[i + 1] = static_cast<long long>(lVerts.size() / 2);
    }
    bool ok = true;
    const hsize_t dNb[1] = {impl_->nb};
    const hsize_t dNb2[2] = {impl_->nb, 2};
    const hsize_t dOff[1] = {impl_->nb + 1};
    const hsize_t dLv[2] = {static_cast<hsize_t>(lVerts.size() / 2), 2};
    ok = ok && writeStaticDS(mb, "ID", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dNb, bIds.data(), cmp);
    ok = ok && writeStaticDS(mb, "CENTROID0", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dNb2, bCent.data(), cmp);
    ok = ok && writeStaticDS(mb, "MASS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, dNb, bMass.data(), cmp);
    ok = ok && writeStaticDS(mb, "INERTIA", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, dNb, bIz.data(), cmp);
    ok = ok && writeStaticDS(mb, "THICKNESS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, dNb, bThk.data(), cmp);
    ok = ok && writeStaticDS(mb, "VERTEX_OFFSETS", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dOff, vOffs.data(), cmp);
    ok = ok && writeStaticDS(mb, "LOCAL_VERTICES", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dLv, lVerts.data(), cmp);
    H5Gclose(mb);

    // ---- MODEL/AEM_INTERFACES ----------------------------------------------
    hid_t mi = H5Gcreate2(model, "AEM_INTERFACES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    std::vector<long long> iIds(ifcs.size()), iPairs(ifcs.size() * 2);
    std::vector<double> iSegs(ifcs.size() * 4);
    std::vector<int> iNsp(ifcs.size());
    for (size_t i = 0; i < ifcs.size(); ++i) {
        iIds[i] = static_cast<long long>(i);
        iPairs[2 * i + 0] = ifcs[i].bi;
        iPairs[2 * i + 1] = ifcs[i].bj;
        iNsp[i] = static_cast<int>(ifcs[i].springs.size());
        // Reconstruct face segment endpoints from spring midpoints along t0
        const auto& b1 = blks[static_cast<size_t>(ifcs[i].bi)];
        double midX = b1.centroid0[0], midY = b1.centroid0[1];
        if (!ifcs[i].springs.empty()) {
            double sx = 0.0, sy = 0.0;
            for (const auto& sp : ifcs[i].springs) { sx += sp.r1_0[0]; sy += sp.r1_0[1]; }
            midX += sx / static_cast<double>(ifcs[i].springs.size());
            midY += sy / static_cast<double>(ifcs[i].springs.size());
        }
        const double hb = 0.5 * ifcs[i].b;
        iSegs[4 * i + 0] = midX - hb * ifcs[i].t0[0];
        iSegs[4 * i + 1] = midY - hb * ifcs[i].t0[1];
        iSegs[4 * i + 2] = midX + hb * ifcs[i].t0[0];
        iSegs[4 * i + 3] = midY + hb * ifcs[i].t0[1];
    }
    const hsize_t dNi[1] = {impl_->ni};
    const hsize_t dNi2[2] = {impl_->ni, 2};
    const hsize_t dNi4[2] = {impl_->ni, 4};
    ok = ok && writeStaticDS(mi, "ID", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dNi, iIds.data(), cmp);
    ok = ok && writeStaticDS(mi, "BLOCK_PAIRS", H5T_STD_I64LE, H5T_NATIVE_LLONG, 2, dNi2, iPairs.data(), cmp);
    ok = ok && writeStaticDS(mi, "FACE_SEGMENTS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dNi4, iSegs.data(), cmp);
    ok = ok && writeStaticDS(mi, "NUM_SPRINGS", H5T_STD_I32LE, H5T_NATIVE_INT, 1, dNi, iNsp.data(), cmp);
    H5Gclose(mi);

    // ---- RESULTS/ON_AEM_BLOCKS ---------------------------------------------
    hid_t rb = H5Gcreate2(res, "ON_AEM_BLOCKS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    h5w::attribute::write(rb, "PARTITION_REDUCTION", std::string("NONE"));
    const hsize_t chunkB = 1;  // 1 step per chunk -> appending never rewrites prior flushed chunks
    const hsize_t tailDisp[2] = {impl_->nb, 3};
    const hsize_t tailEnergy[1] = {4};
    impl_->dsBStep = createExtensibleDS(rb, "STEP", H5T_STD_I32LE, 1, NULL, 256, 0);
    impl_->dsBTime = createExtensibleDS(rb, "TIME", H5T_IEEE_F64LE, 1, NULL, 256, 0);
    impl_->dsDisp = createExtensibleDS(rb, "DISPLACEMENT", H5T_IEEE_F64LE, 3, tailDisp, chunkB, cmp);
    impl_->dsVel = createExtensibleDS(rb, "VELOCITY", H5T_IEEE_F64LE, 3, tailDisp, chunkB, cmp);
    impl_->dsEnergy = createExtensibleDS(rb, "ENERGY", H5T_IEEE_F64LE, 2, tailEnergy, 256, cmp);
    impl_->dsEnergyBal = createExtensibleDS(rb, "ENERGY_BALANCE", H5T_IEEE_F64LE, 2, tailEnergy, 256, cmp);
    impl_->dsActCon = createExtensibleDS(rb, "ACTIVE_CONTACTS", H5T_STD_I32LE, 1, NULL, 256, 0);
    if (impl_->dsDisp >= 0) h5w::attribute::write(impl_->dsDisp, "COMPONENTS", std::string("ux,uy,rz"));
    if (impl_->dsVel >= 0) h5w::attribute::write(impl_->dsVel, "COMPONENTS", std::string("vx,vy,wz"));
    if (impl_->dsEnergy >= 0) h5w::attribute::write(impl_->dsEnergy, "COMPONENTS", std::string("kinetic,internal,gravityWork,contactWork"));
    if (impl_->dsEnergyBal >= 0) h5w::attribute::write(impl_->dsEnergyBal, "COMPONENTS", std::string("dampingWork,removedEnergy,initialKE,residual"));
    H5Gclose(rb);

    // ---- RESULTS/ON_AEM_INTERFACES -----------------------------------------
    hid_t ri = H5Gcreate2(res, "ON_AEM_INTERFACES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    h5w::attribute::write(ri, "PARTITION_REDUCTION", std::string("NONE"));
    const hsize_t tailI[1] = {impl_->ni};
    impl_->dsIStep = createExtensibleDS(ri, "STEP", H5T_STD_I32LE, 1, NULL, 256, 0);
    impl_->dsITime = createExtensibleDS(ri, "TIME", H5T_IEEE_F64LE, 1, NULL, 256, 0);
    impl_->dsDamage = createExtensibleDS(ri, "DAMAGE", H5T_IEEE_F64LE, 2, tailI, chunkB, cmp);
    impl_->dsSep = createExtensibleDS(ri, "SEPARATED", H5T_STD_U8LE, 2, tailI, chunkB, cmp);
    H5Gclose(ri);

    H5Gclose(res);
    H5Gclose(model);
    H5Gclose(st);

    if (!ok || impl_->dsBStep < 0 || impl_->dsDisp < 0 || impl_->dsDamage < 0 || impl_->dsSep < 0) {
        err = "cannot create AEM datasets in " + sname;
        impl_->closeStage();
        return -1;
    }

    if (H5Fflush(impl_->file, H5F_SCOPE_GLOBAL) < 0 || H5Fstart_swmr_write(impl_->file) < 0) {
        err = "cannot start SWMR writing on '" + impl_->cfg.path + "'";
        impl_->closeStage();
        return -1;
    }
    impl_->swmr = true;
    impl_->lastFlush = std::chrono::steady_clock::now();
    impl_->stage = true;
    impl_->T = 0;
    return 0;
}

int AEMWriter::writeOutput(int step, double time, const LadrunoAEMPattern& pat, std::string& err)
{
    if (!impl_->stage) { err = "no stage open"; return -1; }
    const hsize_t t = impl_->T;
    const hsize_t tailDisp[2] = {impl_->nb, 3};
    const hsize_t tailEnergy[1] = {4};
    const hsize_t tailI[1] = {impl_->ni};

    const double energyRow[4] = {
        pat.kineticEnergy(),
        pat.internalEnergy(),
        pat.gravityWork(),
        pat.contactWork()
    };
    const double energyBalRow[4] = {
        pat.dampingWork(),
        pat.removedEnergy(),
        pat.initialKineticEnergy(),
        pat.totalEnergyResidual()
    };
    const int nCon = pat.lastContacts();

    const auto& ifcs = pat.interfaces();
    std::vector<double> dmg(ifcs.size(), 0.0);
    std::vector<uint8_t> sep(ifcs.size(), 0);
    for (size_t i = 0; i < ifcs.size(); ++i) {
        dmg[i] = LadrunoAEMKernel2D::interfaceDamageRatio(ifcs[i]);
        sep[i] = ifcs[i].separated ? 1 : 0;
    }

    if (appendSlab(impl_->dsDisp, H5T_NATIVE_DOUBLE, 3, tailDisp, t, pat.displacements().data()) < 0 ||
        appendSlab(impl_->dsVel, H5T_NATIVE_DOUBLE, 3, tailDisp, t, pat.velocities().data()) < 0 ||
        appendSlab(impl_->dsEnergy, H5T_NATIVE_DOUBLE, 2, tailEnergy, t, energyRow) < 0 ||
        appendSlab(impl_->dsEnergyBal, H5T_NATIVE_DOUBLE, 2, tailEnergy, t, energyBalRow) < 0 ||
        appendSlab(impl_->dsActCon, H5T_NATIVE_INT, 1, NULL, t, &nCon) < 0 ||
        appendSlab(impl_->dsDamage, H5T_NATIVE_DOUBLE, 2, tailI, t, dmg.data()) < 0 ||
        appendSlab(impl_->dsSep, H5T_NATIVE_UINT8, 2, tailI, t, sep.data()) < 0) {
        err = "failed to append AEM payload slabs";
        return -1;
    }

    // Write barrier before committing STEP/TIME axes
    if (H5Fflush(impl_->file, H5F_SCOPE_GLOBAL) < 0) {
        err = "failed to flush before STEP/TIME commit";
        return -1;
    }

    if (appendSlab(impl_->dsBStep, H5T_NATIVE_INT, 1, NULL, t, &step) < 0 ||
        appendSlab(impl_->dsBTime, H5T_NATIVE_DOUBLE, 1, NULL, t, &time) < 0 ||
        appendSlab(impl_->dsIStep, H5T_NATIVE_INT, 1, NULL, t, &step) < 0 ||
        appendSlab(impl_->dsITime, H5T_NATIVE_DOUBLE, 1, NULL, t, &time) < 0) {
        err = "failed to append AEM STEP/TIME axes";
        return -1;
    }

    impl_->T++;
    flushIfDue();
    return 0;
}

int AEMWriter::openStage3D(const LadrunoAEMPattern3D& pat, int step, double time, std::string& err)
{
    if (!impl_->configured) { err = "no output configured"; return -1; }
    if (impl_->file < 0) {
        if (!impl_->created) {
            if (createAEMFile(impl_, err) < 0) return -1;
        } else if (reopenAEMFile(impl_, err) < 0) {
            return -1;
        }
    }
    impl_->closeStage();
    if (impl_->swmr) {
        H5Fflush(impl_->file, H5F_SCOPE_GLOBAL);
        H5Fclose(impl_->file);
        impl_->file = -1;
        impl_->swmr = false;
        if (reopenAEMFile(impl_, err) < 0) return -1;
    }

    const auto& blks = pat.blocks();
    const auto& ifcs = pat.interfaces();
    impl_->nb = static_cast<hsize_t>(blks.size());
    impl_->ni = static_cast<hsize_t>(ifcs.size());
    const int cmp = impl_->cfg.compress;

    std::stringstream ss;
    ss << "MODEL_STAGE[" << impl_->nextStage << "]";
    const std::string sname = ss.str();
    hid_t st = H5Gcreate2(impl_->file, sname.c_str(), H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    if (st < 0) { err = "cannot create " + sname; return -1; }
    impl_->nextStage++;

    h5w::attribute::write(st, "STEP", step);
    h5w::attribute::write(st, "TIME", time);
    h5w::attribute::write(st, "KIND", std::string("transient"));
    h5w::attribute::write(st, "EMPTY_PARTITION", 1);

    hid_t model = H5Gcreate2(st, "MODEL", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    hid_t res = H5Gcreate2(st, "RESULTS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    for (const char* g : {"ON_NODES", "ON_ELEMENTS", "ON_DOMAIN", "ON_REGIONS"}) {
        H5Gclose(H5Gcreate2(res, g, H5P_DEFAULT, impl_->gplist, H5P_DEFAULT));
    }
    hid_t nodes = H5Gcreate2(model, "NODES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    const hsize_t dId[2] = {0, 1}, dCrd[2] = {0, 3};
    H5Dclose(h5w::dataset::createEmpty(nodes, "ID", H5T_STD_I32LE, 2, dId));
    H5Dclose(h5w::dataset::createEmpty(nodes, "COORDINATES", H5T_IEEE_F64LE, 2, dCrd));
    H5Gclose(nodes);
    H5Gclose(H5Gcreate2(model, "ELEMENTS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT));

    // ---- MODEL/AEM_BLOCKS (3D) ---------------------------------------------
    hid_t mb = H5Gcreate2(model, "AEM_BLOCKS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    std::vector<long long> bIds(blks.size()), vOffs(blks.size() + 1, 0);
    std::vector<double> bCent(blks.size() * 3), bMass(blks.size()), bInert(blks.size() * 3);
    std::vector<double> lVerts;
    for (size_t i = 0; i < blks.size(); ++i) {
        bIds[i] = blks[i].bid;
        bCent[3 * i + 0] = blks[i].centroid0[0];
        bCent[3 * i + 1] = blks[i].centroid0[1];
        bCent[3 * i + 2] = blks[i].centroid0[2];
        bMass[i] = blks[i].mass;
        bInert[3 * i + 0] = blks[i].J0[0];
        bInert[3 * i + 1] = blks[i].J0[1];
        bInert[3 * i + 2] = blks[i].J0[2];
        lVerts.insert(lVerts.end(), blks[i].localVerts.begin(), blks[i].localVerts.end());
        vOffs[i + 1] = static_cast<long long>(lVerts.size() / 3);
    }
    bool ok = true;
    const hsize_t dNb[1] = {impl_->nb};
    const hsize_t dNb3[2] = {impl_->nb, 3};
    const hsize_t dOff[1] = {impl_->nb + 1};
    const hsize_t dLv[2] = {static_cast<hsize_t>(lVerts.size() / 3), 3};
    ok = ok && writeStaticDS(mb, "ID", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dNb, bIds.data(), cmp);
    ok = ok && writeStaticDS(mb, "CENTROID0", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dNb3, bCent.data(), cmp);
    ok = ok && writeStaticDS(mb, "MASS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, dNb, bMass.data(), cmp);
    ok = ok && writeStaticDS(mb, "INERTIA", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dNb3, bInert.data(), cmp);
    ok = ok && writeStaticDS(mb, "VERTEX_OFFSETS", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dOff, vOffs.data(), cmp);
    ok = ok && writeStaticDS(mb, "LOCAL_VERTICES", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dLv, lVerts.data(), cmp);
    H5Gclose(mb);

    // ---- MODEL/AEM_INTERFACES (3D, optional when ni == 0) ------------------
    const hsize_t chunkB = 1;
    if (impl_->ni > 0) {
        hid_t mi = H5Gcreate2(model, "AEM_INTERFACES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
        std::vector<long long> iIds(ifcs.size()), iPairs(ifcs.size() * 2);
        std::vector<double> iQuads(ifcs.size() * 12);
        std::vector<int> iNsp(ifcs.size());
        for (size_t i = 0; i < ifcs.size(); ++i) {
            iIds[i] = static_cast<long long>(i);
            iPairs[2 * i + 0] = ifcs[i].bi;
            iPairs[2 * i + 1] = ifcs[i].bj;
            iNsp[i] = static_cast<int>(ifcs[i].springs.size());
            for (int c = 0; c < 12; ++c) {
                iQuads[12 * i + static_cast<size_t>(c)] = ifcs[i].faceQuad0[c];
            }
        }
        const hsize_t dNi[1] = {impl_->ni};
        const hsize_t dNi2[2] = {impl_->ni, 2};
        const hsize_t dNi12[2] = {impl_->ni, 12};
        ok = ok && writeStaticDS(mi, "ID", H5T_STD_I64LE, H5T_NATIVE_LLONG, 1, dNi, iIds.data(), cmp);
        ok = ok && writeStaticDS(mi, "BLOCK_PAIRS", H5T_STD_I64LE, H5T_NATIVE_LLONG, 2, dNi2, iPairs.data(), cmp);
        ok = ok && writeStaticDS(mi, "FACE_QUADS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dNi12, iQuads.data(), cmp);
        ok = ok && writeStaticDS(mi, "NUM_SPRINGS", H5T_STD_I32LE, H5T_NATIVE_INT, 1, dNi, iNsp.data(), cmp);
        H5Gclose(mi);
    }

    // ---- RESULTS/ON_AEM_BLOCKS (3D) ----------------------------------------
    hid_t rb = H5Gcreate2(res, "ON_AEM_BLOCKS", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
    h5w::attribute::write(rb, "PARTITION_REDUCTION", std::string("NONE"));
    const hsize_t tailDisp[2] = {impl_->nb, 6};
    const hsize_t tailEnergy[1] = {4};
    impl_->dsBStep = createExtensibleDS(rb, "STEP", H5T_STD_I32LE, 1, NULL, 256, 0);
    impl_->dsBTime = createExtensibleDS(rb, "TIME", H5T_IEEE_F64LE, 1, NULL, 256, 0);
    impl_->dsDisp = createExtensibleDS(rb, "DISPLACEMENT", H5T_IEEE_F64LE, 3, tailDisp, chunkB, cmp);
    impl_->dsVel = createExtensibleDS(rb, "VELOCITY", H5T_IEEE_F64LE, 3, tailDisp, chunkB, cmp);
    impl_->dsEnergy = createExtensibleDS(rb, "ENERGY", H5T_IEEE_F64LE, 2, tailEnergy, 256, cmp);
    impl_->dsEnergyBal = createExtensibleDS(rb, "ENERGY_BALANCE", H5T_IEEE_F64LE, 2, tailEnergy, 256, cmp);
    impl_->dsActCon = createExtensibleDS(rb, "ACTIVE_CONTACTS", H5T_STD_I32LE, 1, NULL, 256, 0);
    if (impl_->dsDisp >= 0) h5w::attribute::write(impl_->dsDisp, "COMPONENTS", std::string("ux,uy,uz,rx,ry,rz"));
    if (impl_->dsVel >= 0) h5w::attribute::write(impl_->dsVel, "COMPONENTS", std::string("vx,vy,vz,wx,wy,wz"));
    if (impl_->dsEnergy >= 0) h5w::attribute::write(impl_->dsEnergy, "COMPONENTS", std::string("kinetic,internal,gravityWork,contactWork"));
    if (impl_->dsEnergyBal >= 0) h5w::attribute::write(impl_->dsEnergyBal, "COMPONENTS", std::string("dampingWork,removedEnergy,initialKE,residual"));
    H5Gclose(rb);

    // ---- RESULTS/ON_AEM_INTERFACES (3D, optional when ni == 0) -------------
    if (impl_->ni > 0) {
        hid_t ri = H5Gcreate2(res, "ON_AEM_INTERFACES", H5P_DEFAULT, impl_->gplist, H5P_DEFAULT);
        h5w::attribute::write(ri, "PARTITION_REDUCTION", std::string("NONE"));
        const hsize_t tailI[1] = {impl_->ni};
        impl_->dsIStep = createExtensibleDS(ri, "STEP", H5T_STD_I32LE, 1, NULL, 256, 0);
        impl_->dsITime = createExtensibleDS(ri, "TIME", H5T_IEEE_F64LE, 1, NULL, 256, 0);
        impl_->dsDamage = createExtensibleDS(ri, "DAMAGE", H5T_IEEE_F64LE, 2, tailI, chunkB, cmp);
        impl_->dsSep = createExtensibleDS(ri, "SEPARATED", H5T_STD_U8LE, 2, tailI, chunkB, cmp);
        H5Gclose(ri);
    }

    H5Gclose(res);
    H5Gclose(model);
    H5Gclose(st);

    const bool ifaceOk = (impl_->ni == 0) || (impl_->dsDamage >= 0 && impl_->dsSep >= 0);
    if (!ok || impl_->dsBStep < 0 || impl_->dsDisp < 0 || !ifaceOk) {
        err = "cannot create 3D AEM datasets in " + sname;
        impl_->closeStage();
        return -1;
    }

    if (H5Fflush(impl_->file, H5F_SCOPE_GLOBAL) < 0 || H5Fstart_swmr_write(impl_->file) < 0) {
        err = "cannot start SWMR writing on '" + impl_->cfg.path + "'";
        impl_->closeStage();
        return -1;
    }
    impl_->swmr = true;
    impl_->lastFlush = std::chrono::steady_clock::now();
    impl_->stage = true;
    impl_->T = 0;
    return 0;
}

int AEMWriter::writeOutput3D(int step, double time, const LadrunoAEMPattern3D& pat, std::string& err)
{
    if (!impl_->stage) { err = "no stage open"; return -1; }
    const hsize_t t = impl_->T;
    const hsize_t tailDisp[2] = {impl_->nb, 6};
    const hsize_t tailEnergy[1] = {4};

    std::vector<double> disp6, vel6;
    if (pat.getBlockData("disp", -1, disp6) < 0 || pat.getBlockData("vel", -1, vel6) < 0) {
        err = "failed to query 3D block disp/vel";
        return -1;
    }

    const double energyRow[4] = {
        pat.kineticEnergy(),
        pat.internalEnergy(),
        pat.gravityWork(),
        pat.contactWork()
    };
    const double energyBalRow[4] = {
        pat.dampingWork(),
        pat.removedEnergy(),
        pat.initialKineticEnergy(),
        pat.totalEnergyResidual()
    };
    const int nCon = pat.lastContacts();

    if (appendSlab(impl_->dsDisp, H5T_NATIVE_DOUBLE, 3, tailDisp, t, disp6.data()) < 0 ||
        appendSlab(impl_->dsVel, H5T_NATIVE_DOUBLE, 3, tailDisp, t, vel6.data()) < 0 ||
        appendSlab(impl_->dsEnergy, H5T_NATIVE_DOUBLE, 2, tailEnergy, t, energyRow) < 0 ||
        appendSlab(impl_->dsEnergyBal, H5T_NATIVE_DOUBLE, 2, tailEnergy, t, energyBalRow) < 0 ||
        appendSlab(impl_->dsActCon, H5T_NATIVE_INT, 1, NULL, t, &nCon) < 0) {
        err = "failed to append 3D AEM block payload slabs";
        return -1;
    }

    if (impl_->ni > 0) {
        const hsize_t tailI[1] = {impl_->ni};
        const auto& ifcs = pat.interfaces();
        std::vector<double> dmg(ifcs.size(), 0.0);
        std::vector<uint8_t> sep(ifcs.size(), 0);
        for (size_t i = 0; i < ifcs.size(); ++i) {
            dmg[i] = LadrunoAEMKernel3D::interfaceDamageRatio3D(ifcs[i]);
            sep[i] = ifcs[i].separated ? 1 : 0;
        }
        if (appendSlab(impl_->dsDamage, H5T_NATIVE_DOUBLE, 2, tailI, t, dmg.data()) < 0 ||
            appendSlab(impl_->dsSep, H5T_NATIVE_UINT8, 2, tailI, t, sep.data()) < 0) {
            err = "failed to append 3D AEM interface payload slabs";
            return -1;
        }
    }

    if (H5Fflush(impl_->file, H5F_SCOPE_GLOBAL) < 0) {
        err = "failed to flush before 3D STEP/TIME commit";
        return -1;
    }

    if (appendSlab(impl_->dsBStep, H5T_NATIVE_INT, 1, NULL, t, &step) < 0 ||
        appendSlab(impl_->dsBTime, H5T_NATIVE_DOUBLE, 1, NULL, t, &time) < 0) {
        err = "failed to append 3D AEM block STEP/TIME axes";
        return -1;
    }
    if (impl_->ni > 0) {
        if (appendSlab(impl_->dsIStep, H5T_NATIVE_INT, 1, NULL, t, &step) < 0 ||
            appendSlab(impl_->dsITime, H5T_NATIVE_DOUBLE, 1, NULL, t, &time) < 0) {
            err = "failed to append 3D AEM interface STEP/TIME axes";
            return -1;
        }
    }

    impl_->T++;
    flushIfDue();
    return 0;
}

void AEMWriter::flush(void)
{
    if (impl_->file >= 0) H5Fflush(impl_->file, H5F_SCOPE_GLOBAL);
    impl_->lastFlush = std::chrono::steady_clock::now();
}

void AEMWriter::flushIfDue(void)
{
    if (impl_->file < 0) return;
    const double since = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - impl_->lastFlush).count();
    if (impl_->cfg.flushSeconds <= 0.0 || since >= impl_->cfg.flushSeconds) {
        flush();
    }
}

void AEMWriter::close(void)
{
    impl_->closeStage();
    if (impl_->file >= 0) {
        H5Fflush(impl_->file, H5F_SCOPE_GLOBAL);
        H5Fclose(impl_->file);
    }
    if (impl_->gplist >= 0) H5Pclose(impl_->gplist);
    impl_->file = -1;
    impl_->gplist = -1;
    impl_->swmr = false;
    impl_->configured = false;
    impl_->created = false;
    ladruno::guardlock::release(impl_->guard);
    impl_->guard = nullptr;
}

#else  // !_HDF5

bool hdf5Available(void) { return false; }

int readAEMModel2D(const std::string&, AEMModel2D&, std::vector<std::string>& problems)
{
    problems.assign(1, "this build has no HDF5 (_HDF5): `aem model` is unavailable");
    return -1;
}

int readAEMBlocksModel(const std::string&, AEMBlocksModel&, std::vector<std::string>& problems)
{
    problems.assign(1, "this build has no HDF5 (_HDF5): `-aemModel` is unavailable");
    return -1;
}

struct AEMWriter::Impl { WriterConfig cfg; };
AEMWriter::AEMWriter() : impl_(new Impl) {}
AEMWriter::~AEMWriter() { delete impl_; }
bool AEMWriter::isConfigured(void) const { return false; }
bool AEMWriter::isOpen(void) const { return false; }
bool AEMWriter::stageOpen(void) const { return false; }
void AEMWriter::closeStage(void) {}
int AEMWriter::numOutputs(void) const { return 0; }
const WriterConfig& AEMWriter::config(void) const { return impl_->cfg; }
int AEMWriter::open(const WriterConfig&, int, std::string& err) { err = "no HDF5 (_HDF5)"; return -1; }
int AEMWriter::openStage(const LadrunoAEMPattern&, int, double, std::string& err) { err = "no HDF5"; return -1; }
int AEMWriter::openStage3D(const LadrunoAEMPattern3D&, int, double, std::string& err) { err = "no HDF5"; return -1; }
int AEMWriter::writeOutput(int, double, const LadrunoAEMPattern&, std::string& err) { err = "no HDF5"; return -1; }
int AEMWriter::writeOutput3D(int, double, const LadrunoAEMPattern3D&, std::string& err) { err = "no HDF5"; return -1; }
void AEMWriter::flush(void) {}
void AEMWriter::flushIfDue(void) {}
void AEMWriter::close(void) {}

#endif

}  // namespace ladruno_aem_io
