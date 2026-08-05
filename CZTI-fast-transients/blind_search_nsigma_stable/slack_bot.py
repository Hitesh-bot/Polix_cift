import os
from slack_sdk import WebClient
from slack_sdk.errors import SlackApiError
import yaml

try:
    slack_token = os.environ["SLACK_TOKEN"]
    sc = WebClient(token=slack_token)
except:
    print("SLACK_TOKEN environment variable not set. Slack notifications will be disabled.")
    sc = None

config_file = os.path.dirname(__file__) + "/config.yaml"
with open(config_file, "r") as f:
    config = yaml.safe_load(f)
    slack_log_updates = config["slack_log_updates"]
    slack_plot_updates = config["slack_plot_updates"]
    cift_log_channel = config["log_channel"]


def cift_message(message, channel=cift_log_channel):
    if not slack_log_updates:
        return
    try:
        sc.chat_postMessage(channel=channel, text=message)
    except SlackApiError as e:
        print(f"Error sending message to Slack; {e.response['error']}")


def upload_images_to_slack(image_directory, channel_id):
    if not slack_plot_updates:
        return
    files_to_upload = []
    for filename in os.listdir(image_directory):
        if filename.endswith((".jpg", ".png", ".gif", ".jpeg")):
            filepath = os.path.join(image_directory, filename)
            files_to_upload.append({"file": filepath, "title": filename})

    if not files_to_upload:
        print("No images found in the directory.")
        return

    try:
        sc.files_upload_v2(
            channel=channel_id,
            initial_comment="LC Plots:",
            file_uploads=files_to_upload,
        )
        print("All images uploaded in one message successfully.")
    except SlackApiError as e:
        print(f"Error uploading files: {e.response['error']}")
