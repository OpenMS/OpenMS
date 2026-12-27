#!/usr/bin/env python3
"""Write the ONNX models with a wrong output layout that PeptDeepInference_test and pyOpenMS's
test_PeptDeep.py use to check that the PeptDeep predictors refuse them.

All take PeptDeep's 'aa_indices' input ([batch, length + 2], the peptide with its terminal tokens) and
answer with a constant tensor:
  peptdeep_ms2_layout_4channels.onnx    [batch, length - 1, 4]  (b/y channels without the modloss ones)
  peptdeep_ms2_layout_short.onnx        [batch, length - 2, 8]  (one cleavage position short)
  peptdeep_ms2_layout_float16.onnx      [batch, length - 1, 8], float16 (the right shape, another element type)
  peptdeep_ms2_layout_7rows.onnx        [batch, 7, 8]           (fixed rows: too few for peptides of more than 8 residues)
  peptdeep_scalar_layout_constant.onnx  [1]                     (RT/CCS: one value whatever the batch)
  peptdeep_scalar_layout_2channels.onnx [batch, 2]              (RT/CCS: two values per peptide)
  peptdeep_scalar_layout_batch1.onnx    [1]                     (RT/CCS: a valid model with a fixed batch of one,
                                                                 'aa_indices' [1, length + 2])

Usage: make_peptdeep_layout_test_models.py <output directory>
"""

import sys
from pathlib import Path

import onnx
from onnx import TensorProto, helper


def const(name, values):
    return helper.make_node("Constant", [], [name], value=helper.make_tensor(name, TensorProto.INT64, [len(values)], values))


def finish(nodes, graph_name, output, output_shape, element_type=TensorProto.FLOAT, batch="batch_size"):
    graph = helper.make_graph(
        nodes, graph_name,
        [helper.make_tensor_value_info("aa_indices", TensorProto.INT64, [batch, "seq_length"])],
        [helper.make_tensor_value_info(output, element_type, output_shape)])
    m = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17)], producer_name="OpenMS test")
    m.ir_version = 8  # readable by older ONNX Runtime releases too
    onnx.checker.check_model(m)
    return m


def scalar_model(channels, batch="batch_size"):
    """aa_indices [B, L] -> ConstantOfShape([B, channels]) = 0.5, or [1] if channels is None"""
    if channels is None:
        nodes = [const("out_shape", [1])]
        shape = [1]
    else:
        nodes = [
            helper.make_node("Shape", ["aa_indices"], ["shape"]),
            const("zero", [0]), const("one", [1]),
            helper.make_node("Slice", ["shape", "zero", "one"], ["batch"]),
            const("channels", [channels]),
            helper.make_node("Concat", ["batch", "channels"], ["out_shape"], axis=0),
        ]
        shape = ["batch_size", channels]
    nodes.append(helper.make_node("ConstantOfShape", ["out_shape"], ["prediction"],
                                  value=helper.make_tensor("v", TensorProto.FLOAT, [1], [0.5])))
    return finish(nodes, "peptdeep_scalar_layout_test", "prediction", shape, batch=batch)


def fixed_rows_model(rows, channels=8):
    """aa_indices [B, L] -> ConstantOfShape([B, rows, channels]) = 0.5"""
    nodes = [
        helper.make_node("Shape", ["aa_indices"], ["shape"]),
        const("zero", [0]), const("one", [1]),
        helper.make_node("Slice", ["shape", "zero", "one"], ["batch"]),
        const("rows_channels", [rows, channels]),
        helper.make_node("Concat", ["batch", "rows_channels"], ["out_shape"], axis=0),
        helper.make_node("ConstantOfShape", ["out_shape"], ["ms2_intensities"],
                         value=helper.make_tensor("v", TensorProto.FLOAT, [1], [0.5])),
    ]
    return finish(nodes, "peptdeep_ms2_layout_test", "ms2_intensities", ["batch_size", rows, channels])


def model(rows_offset, channels, element_type=TensorProto.FLOAT):
    """aa_indices [B, L] -> ConstantOfShape([B, L - 3 + rows_offset, channels]) = 0.5"""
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
    return finish(nodes, "peptdeep_ms2_layout_test", "ms2_intensities", ["batch_size", "frag_position", channels], element_type)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    onnx.save(model(0, 4), out / "peptdeep_ms2_layout_4channels.onnx")
    onnx.save(model(-1, 8), out / "peptdeep_ms2_layout_short.onnx")
    onnx.save(model(0, 8, TensorProto.FLOAT16), out / "peptdeep_ms2_layout_float16.onnx")
    onnx.save(fixed_rows_model(7), out / "peptdeep_ms2_layout_7rows.onnx")
    onnx.save(scalar_model(None), out / "peptdeep_scalar_layout_constant.onnx")
    onnx.save(scalar_model(2), out / "peptdeep_scalar_layout_2channels.onnx")
    onnx.save(scalar_model(None, batch=1), out / "peptdeep_scalar_layout_batch1.onnx")
