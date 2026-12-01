#!/usr/bin/env python3
"""Write the ONNX models with a wrong MS2 output layout that PeptDeepInference_test and pyOpenMS's
test_PeptDeep.py use to check that PeptDeepMS2Inference refuses them.

All take PeptDeep's 'aa_indices' input ([batch, length + 2], the peptide with its terminal tokens) and
answer with a constant tensor:
  peptdeep_ms2_layout_4channels.onnx    [batch, length - 1, 4]  (b/y channels without the modloss ones)
  peptdeep_ms2_layout_short.onnx        [batch, length - 2, 8]  (one cleavage position short)
  peptdeep_ms2_layout_float16.onnx      [batch, length - 1, 8], float16 (the right shape, another element type)

Usage: make_peptdeep_layout_test_models.py <output directory>
"""

import sys
from pathlib import Path

import onnx
from onnx import TensorProto, helper


def model(rows_offset, channels, element_type=TensorProto.FLOAT):
    """aa_indices [B, L] -> ConstantOfShape([B, L - 3 + rows_offset, channels]) = 0.5"""
    const = lambda name, values: helper.make_node(
        "Constant", [], [name], value=helper.make_tensor(name, TensorProto.INT64, [len(values)], values))
    nodes = [
        helper.make_node("Shape", ["aa_indices"], ["shape"]),
        const("zero", [0]), const("one", [1]), const("two", [2]),
        helper.make_node("Slice", ["shape", "zero", "one"], ["batch"]),
        helper.make_node("Slice", ["shape", "one", "two"], ["length"]),
        const("offset", [-3 + rows_offset]),
        helper.make_node("Add", ["length", "offset"], ["rows"]),
        const("channels", [channels]),
        helper.make_node("Concat", ["batch", "rows", "channels"], ["out_shape"], axis=0),
        helper.make_node("ConstantOfShape", ["out_shape"], ["ms2_intensities"],
                         value=helper.make_tensor("v", element_type, [1], [0.5])),
    ]
    graph = helper.make_graph(
        nodes, "peptdeep_ms2_layout_test",
        [helper.make_tensor_value_info("aa_indices", TensorProto.INT64, ["batch_size", "seq_length"])],
        [helper.make_tensor_value_info("ms2_intensities", element_type, ["batch_size", "frag_position", channels])])
    m = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17)], producer_name="OpenMS test")
    m.ir_version = 8  # readable by older ONNX Runtime releases too
    onnx.checker.check_model(m)
    return m


if __name__ == "__main__":
    out = Path(sys.argv[1])
    onnx.save(model(0, 4), out / "peptdeep_ms2_layout_4channels.onnx")
    onnx.save(model(-1, 8), out / "peptdeep_ms2_layout_short.onnx")
    onnx.save(model(0, 8, TensorProto.FLOAT16), out / "peptdeep_ms2_layout_float16.onnx")
