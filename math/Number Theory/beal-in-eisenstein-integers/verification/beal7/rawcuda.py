"""Minimal raw-CUDA launcher (2026-12-15, lane uncond7): compile CUDA C with the NVRTC that ships in torch/lib,
load it with the driver API (nvcuda.dll) into torch's primary context, launch on torch tensors' device pointers.
No nvcc, numba-NVVM or cupy on this machine; this is the only fused-kernel route found."""
import ctypes, os, glob
import torch

_tl = os.path.join(os.path.dirname(torch.__file__), "lib")
os.add_dll_directory(_tl)
_nvrtc = ctypes.CDLL(sorted(glob.glob(os.path.join(_tl, "nvrtc64_*_0.dll")))[0])
_cu = ctypes.WinDLL("nvcuda.dll")


def _chk_nvrtc(r, prog=None):
    if r != 0:
        log = ""
        if prog is not None:
            n = ctypes.c_size_t()
            _nvrtc.nvrtcGetProgramLogSize(prog, ctypes.byref(n))
            buf = ctypes.create_string_buffer(n.value)
            _nvrtc.nvrtcGetProgramLog(prog, buf)
            log = buf.value.decode(errors="replace")
        raise RuntimeError(f"NVRTC error {r}\n{log}")


def _chk_cu(r, what):
    if r != 0:
        s = ctypes.c_char_p()
        _cu.cuGetErrorString(r, ctypes.byref(s))
        raise RuntimeError(f"CUDA driver error {r} in {what}: {s.value}")


def compile_kernel(src, name, arch=None):
    torch.zeros(1, device="cuda")  # make torch's primary context current on this thread
    if arch is None:
        maj, mnr = torch.cuda.get_device_capability(0)
        arch = f"sm_{maj}{mnr}"
    prog = ctypes.c_void_p()
    _chk_nvrtc(_nvrtc.nvrtcCreateProgram(ctypes.byref(prog), src.encode(), b"k.cu", 0, None, None))
    opts = [f"--gpu-architecture={arch}".encode(), b"--std=c++17"]
    arr = (ctypes.c_char_p * len(opts))(*opts)
    _chk_nvrtc(_nvrtc.nvrtcCompileProgram(prog, len(opts), arr), prog)
    n = ctypes.c_size_t()
    _chk_nvrtc(_nvrtc.nvrtcGetCUBINSize(prog, ctypes.byref(n)))
    cubin = ctypes.create_string_buffer(n.value)
    _chk_nvrtc(_nvrtc.nvrtcGetCUBIN(prog, cubin))
    mod = ctypes.c_void_p()
    _chk_cu(_cu.cuModuleLoadData(ctypes.byref(mod), cubin), "cuModuleLoadData")
    fn = ctypes.c_void_p()
    _chk_cu(_cu.cuModuleGetFunction(ctypes.byref(fn), mod, name.encode()), "cuModuleGetFunction")
    return Kernel(fn, mod)


class Kernel:
    def __init__(self, fn, mod):
        self.fn, self.mod = fn, mod

    def __call__(self, grid, block, args, shared=0):
        """args: list of (ctypes type, value) or torch tensors (passed as device pointers)."""
        holders = []
        for a in args:
            if isinstance(a, torch.Tensor):
                assert a.is_cuda and a.is_contiguous()
                holders.append(ctypes.c_uint64(a.data_ptr()))
            else:
                t, v = a
                holders.append(t(v))
        ptrs = (ctypes.c_void_p * len(holders))(*[ctypes.cast(ctypes.pointer(h), ctypes.c_void_p) for h in holders])
        stream = ctypes.c_void_p(torch.cuda.current_stream().cuda_stream)
        gx, gy, gz = (tuple(grid) + (1, 1))[:3]
        bx, by, bz = (tuple(block) + (1, 1))[:3]
        _chk_cu(_cu.cuLaunchKernel(self.fn, gx, gy, gz, bx, by, bz, shared, stream, ptrs, None), "cuLaunchKernel")


if __name__ == "__main__":
    src = r'''extern "C" __global__ void twice(const long long* a, long long* b, int n) {
        int i = blockIdx.x * blockDim.x + threadIdx.x; if (i < n) b[i] = 2 * a[i] + 1; }'''
    k = compile_kernel(src, "twice")
    a = torch.arange(1000, device="cuda", dtype=torch.int64)
    b = torch.zeros_like(a)
    k((4,), (256,), [a, b, (ctypes.c_int, 1000)])
    torch.cuda.synchronize()
    print("raw kernel ok:", bool((b == 2 * a + 1).all().item()), b[:5].tolist())
