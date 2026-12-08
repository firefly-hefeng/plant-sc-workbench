"""Independent upstream file utilities."""
FIELDS = {
    "external_h5ad": ("H5AD","本地研究对象"), "output_folder": ("directory","新的输出目录"),
    "capture_key": ("obs column","物理捕获字段"), "counts_layer": ("matrix slot","整数计数层"),
    "batch_from_capture": ("boolean","用捕获 ID 登记技术批次"),
    "modality": ("scRNA | snRNA","测量模态"),
    "libraries": ("H5AD[] + JSON","逐捕获整数矩阵与文库表"),
}
TOOLS = {
    "split_captures": ("按物理捕获拆分", "external_h5ad output_folder capture_key? counts_layer? modality? batch_from_capture?", "libraries"),
}


def _fields(names):
    items = []
    for token in names.split():
        key = token.rstrip("?")
        dtype, label = FIELDS[key]
        items.append({"id": key, "label": label, "type": dtype, "required": key == token})
    return items


def catalog():
    return [{"action": key, "title": title, "inputs": _fields(inputs), "outputs": _fields(outputs)}
            for key, (title, inputs, outputs) in TOOLS.items()]


def execute(name, args):
    if name == "split_captures":
        from .capture_inputs import split_file
        return {"libraries": split_file(args["external_h5ad"], args["output_folder"], args.get("capture_key","capture"),
                             args.get("counts_layer"), args.get("modality"), args.get("batch_from_capture", False))}
    raise KeyError("该工具未在上游工具目录中提供。")
