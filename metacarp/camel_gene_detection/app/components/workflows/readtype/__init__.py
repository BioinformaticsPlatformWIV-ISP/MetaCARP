from metacarp.camel_gene_detection.app.components.workflows.readtype.illuminahelper import IlluminaHelper
from metacarp.camel_gene_detection.app.components.workflows.readtype.onthelper import ONTHelper

helper_by_input_type = {
    'illumina': IlluminaHelper,
    'ont': ONTHelper
}
